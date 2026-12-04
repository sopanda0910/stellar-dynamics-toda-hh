"""Idea 2: predict where HH becomes chaotic from resonance overlap (Chirikov),
using each integrable starting point's first-order resonances.

On one energy surface the tori are labelled by the section rotation number
rho = Omega_2 / (Omega_1 + Omega_2) (0 on the resonant torus u = 0, rho_loop at
the loop orbit). Every first-order resonance K.Omegabar = 0 found by
scripts/resonances.py's analysis is a pendulum with libration frequency
nu = sqrt(2 G |h_K|); its half-width in s = K.Omegabar is 2 sqrt(2 G |h_K|),
converted to rotation-number units with |d rho / d s| along the energy surface:
    w_K = 2 sqrt(2 G |h_K|) |d rho / d s|.
Chirikov parameter of neighbouring resonances i < j (in rho):
    s_ij = (w_i + w_j) / (rho_j - rho_i),   s >= 1 (in practice ~2/3) -> merged into a chaotic sea.
Also reported: the fraction of [0, rho_loop] covered by resonance zones.
The oscillator normal form (integrable, 1:1 resonance only) has no other
resonances, so it predicts no overlap at any energy.

References: Toda (first order) and the structurally fitted Toda member.
Compared with HH's measured chaotic fraction (results/regular_fraction_hh.txt).

Writes results/chirikov_overlap.txt, figures/06_structural_member/chirikov_overlap.png
"""
import pickle
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from resonances import ENERGIES, analyse, load_rows_file, SUF7# noqa: E402
from second_order import rows_of  # noqa: E402
from todahh import plotstyle as ps  # noqa: E402

FIT = {round(r[0], 5): r for r in np.loadtxt(ROOT / "results" / "toda_family_fit.txt")}


def zones(a):
    """Resonance zones on the u >= 0 side: (rho centre, half-width, K, |h|, G)."""
    us, Ob = a["us"], a["Ob"]
    rho = Ob[:, 1] / Ob.sum(1)
    out = []
    for r in a["res"]:
        K = np.array(r["k"])
        if r["u"] < -1e-6:
            continue                      # mirror side: same zones by symmetry
        i = int(np.clip(np.searchsorted(us, r["u"]), 1, len(us) - 2))
        s = Ob @ K
        d = (rho[i + 1] - rho[i - 1]) / (s[i + 1] - s[i - 1])
        w = 2 * np.sqrt(2 * abs(r["G"]) * r["hK"]) * abs(d)
        rc = 0.0 if K[0] == 0 else float(np.interp(r["u"], us, rho))
        out.append((rc, w, tuple(K), r["hK"], r["G"]))
    out.sort()
    rho_loop = np.polyval(np.polyfit(us[us > 0.9], rho[us > 0.9], 2), 1.0)
    return out, rho_loop


def overlap(z, rho_loop):
    """Largest Chirikov parameter among neighbours, and covered fraction of [0, rho_loop]."""
    s_max, pair = 0.0, None
    for (r1, w1, k1, *_), (r2, w2, k2, *_) in zip(z[:-1], z[1:]):
        if r2 - r1 < 1e-9:
            continue
        s = (w1 + w2) / (r2 - r1)
        if s > s_max:
            s_max, pair = s, (k1, k2)
    # robust version: only the two dominant resonances, the triple-orbit island
    # (0,3) and the 1/5 loop chain (1,-4); 0 while the 1/5 chain lies beyond rho_loop
    d = {k: (r, w) for r, w, k, *_ in z}
    if (0, 3) in d and (1, -4) in d:
        s_main = (d[(0, 3)][1] + d[(1, -4)][1]) / (d[(1, -4)][0] - d[(0, 3)][0])
    else:
        s_main = d[(0, 3)][1] / 0.2 if (0, 3) in d else np.nan   # edge of the triple island vs rho = 1/5
    return s_max, pair, s_main


def main():
    refs = {"Toda": load_rows_file("resonance_rows.pkl"),
            "structural Toda member": load_rows_file("structural_rows.pkl")}
    rows = []
    for E in ENERGIES:
        line = [E]
        for name, out in refs.items():
            if name == "Toda":
                rs, E2 = rows_of(E, out), E
            else:
                k = FIT[round(E, 5)][2]
                rs = sorted([o for o in out if abs(o["E"] - E) < 1e-9 and o["rows"] is not None],
                            key=lambda r: r["E_T"])
                E2 = E / k
            a = analyse(E2, rs)
            z, rl = zones(a)
            s, pair, s_main = overlap(z, rl)
            desc = ", ".join(f"K={k} rho={r:.3f}±{w:.3f}" for r, w, k, *_ in z if w > 1e-4)
            print(f"E={E:.4f} {name:24s} rho_loop={rl:.3f} | zones: {desc} | max s = {s:.2f} {pair} | "
                  f"s(triple, 1/5) = {s_main:.2f}", flush=True)
            line += [rl, s, s_main]
        rows.append(line)
    R = np.array(rows)
    np.savetxt(ROOT / "results" / f"chirikov_overlap{SUF7}.txt", R, fmt="%.5g",
               header="E rho_loop_Toda s_max_Toda s_main_Toda rho_loop_struct s_max_struct s_main_struct")
    plot(R)


def onset(E, s, thr):
    i = np.nonzero((s[:-1] < thr) & (s[1:] >= thr))[0]
    return E[i[0]] + (thr - s[i[0]]) * (E[i[0] + 1] - E[i[0]]) / (s[i[0] + 1] - s[i[0]]) if len(i) else np.nan


def plot(R):
    ps.use()
    reg = np.loadtxt(ROOT / "results" / "regular_fraction_hh.txt")
    fig, ax = plt.subplots(1, 2, figsize=(15, 5.6), layout="constrained", sharey=True)
    for a, (cT, cS, ttl) in zip(ax, [(2, 5, "(a) All first-order resonances: largest s of any neighbouring pair"),
                                     (3, 6, "(b) Two main resonances only: triple-orbit island and 1/5 chain")]):
        a.plot(R[:, 0], R[:, cT], "s--", color="C3", label="plain Toda, 1st-order PT")
        a.plot(R[:, 0], R[:, cS], "*--", color="C2", ms=11, lw=2, label="structural member, 1st-order PT")
        a.plot(R[:, 0], 0 * R[:, 0], "-.", color="#08519c", lw=2, label="oscillator normal form (s = 0)")
        a.axhline(1, color="k", lw=0.8)
        a.axhline(2 / 3, color="k", lw=0.8, ls=":")
        a.text(0.031, 1.03, "s = 1 (Chirikov)", fontsize=8.5)
        a.text(0.031, 0.69, "s = 2/3 (empirical)", fontsize=8.5)
        for c, col in ((cT, "C3"), (cS, "C2")):
            for thr in (2 / 3, 1):
                e = onset(R[:, 0], R[:, c], thr)
                if np.isfinite(e):
                    a.axvline(e, color=col, lw=0.7, ls=":" if thr < 1 else "-", alpha=0.6)
        a.set(xlabel="HH energy E", title=ttl, ylim=(-0.05, 2.4))
        t = a.twinx()
        t.fill_between(reg[:, 0], 0, 1 - reg[:, 1], color="0.6", alpha=0.25, step=None)
        t.plot(reg[:, 0], 1 - reg[:, 1], "k-", lw=1.5)
        t.set_ylim(-0.02, 1.0)
        t.set_ylabel("HH chaotic fraction of the section (grey)")
        t.grid(False)
        a.set_zorder(t.get_zorder() + 1); a.patch.set_visible(False)     # predictions drawn over the grey fill
        h, l = a.get_legend_handles_labels()
        h.append(plt.Line2D([], [], color="k", lw=1.5)); l.append("HH chaotic fraction (numerical, SALI), right axis")
        a.legend(h, l, fontsize=8.5, loc="upper left")
    ax[0].set_ylabel("Chirikov overlap parameter s = (w₁ + w₂) / Δρ")
    fig.suptitle("Predicted resonance overlap vs HH's measured chaos, as a function of HH energy E "
                 "(thin vertical lines: predicted onset, dotted s = 2/3, solid s = 1)", fontsize=12)
    fig.savefig(ps.figpath(f"chirikov_overlap{SUF7}.png"))
    for name, c in (("Toda s_max", 2), ("Toda s_main", 3), ("struct s_max", 5), ("struct s_main", 6)):
        print(f"{name}: onset s=2/3 at E={onset(R[:, 0], R[:, c], 2 / 3):.4f}, s=1 at E={onset(R[:, 0], R[:, c], 1):.4f}")
    ch = 1 - reg[:, 1]
    print("HH chaotic fraction reaches 10% / 30% / 50% at E =",
          [round(float(np.interp(f, ch, reg[:, 0])), 4) for f in (0.1, 0.3, 0.5)])


if __name__ == "__main__":
    if "--plot" in sys.argv:
        plot(np.loadtxt(ROOT / "results" / f"chirikov_overlap{SUF7}.txt"))
    else:
        main()

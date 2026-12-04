"""Chaos-onset prediction on a dense energy grid (structural Toda member).

For each E in ENERGIES_D the structural member kappa Phi_T(a x) is fitted to HH
over the allowed region (as scripts/toda_family_fit.py), its tori are built
(rows cached in results/dense_rows.pkl; the six original energies reuse
results/structural_rows.pkl), and the Chirikov overlap of its first-order
resonances is computed exactly as in scripts/chirikov_overlap.py:
    s_max  : largest overlap of any neighbouring pair of resonance zones,
    s_main : triple island (0,3) with the 1/5 chain only.
Compared with HH's measured chaotic fraction (results/regular_fraction_hh.txt):
onset energies (s = 2/3, 1) and the effective threshold, i.e. the value of s
at which HH is 10 / 30 / 50 % chaotic. Plain Toda (6 energies, from
results/chirikov_overlap.txt) is shown for comparison.

Writes results/chirikov_dense.txt, figures/06_structural_member/chirikov_dense.png
"""
import pickle
import sys
from multiprocessing import Pool
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from resonances import analyse, load_rows_file, SUF7# noqa: E402
from chirikov_overlap import zones, overlap  # noqa: E402
from sensitivity_members import row, rows_m  # noqa: E402
from toda_family_fit import region  # noqa: E402
from todahh.potentials import phi_hh, phi_toda  # noqa: E402
from todahh import plotstyle as ps  # noqa: E402

ENERGIES_D = [1 / 12, 0.09, 0.095, 0.10, 0.105, 0.11, 0.115, 0.12, 0.125, 0.13, 0.135, 0.14, 0.145, 0.15]
OLD = {round(r[0], 5): r for r in np.loadtxt(ROOT / "results" / "toda_family_fit.txt")}


def fit_member(E):
    x, y = region(E)
    V = phi_hh(x, y)
    s = least_squares(lambda p: (V - p[1] * phi_toda(p[0] * x, p[0] * y) - p[2]) / E, [1.15, 0.6, 0.0])
    return s.x  # a, kappa, c


def main():
    members = {}
    for E in ENERGIES_D:
        key = round(E, 5)
        members[key] = tuple(OLD[key][1:4]) if key in OLD else tuple(fit_member(E))
    old_rows = load_rows_file("structural_rows.pkl")
    cache = ROOT / "results" / "dense_rows.pkl"
    new = [k for k in members if k not in OLD]
    if cache.exists():
        dense = load_rows_file("dense_rows.pkl")
    else:
        tasks = [((k, 0.0, 0.0), k, a, kap, ET) for k in new for (a, kap, c) in [members[k]]
                 for ET in rows_m(k, a, kap, c)]
        with Pool(14) as pool:
            dense = pool.map(row, tasks, chunksize=1)
        cache.write_bytes(pickle.dumps(dense))
    table = []
    for k, (a, kap, c) in members.items():
        if k in OLD:
            rs = [o for o in old_rows if abs(o["E"] - k) < 1e-4 and o["rows"] is not None]
        else:
            rs = [o for o in dense if o["key"][0] == k and o["rows"] is not None]
        rs = sorted(rs, key=lambda r: r["E_T"])
        if len(rs) < 4:
            print(f"E={k}: too few rows"); continue
        res = analyse(k / kap, rs)
        z, rl = zones(res)
        s_max, pair, s_main = overlap(z, rl)
        table.append((k, a, kap, rl, s_max, s_main))
        print(f"E={k:.4f} a={a:.3f} kappa={kap:.3f}: rho_loop={rl:.3f} s_max={s_max:.2f} {pair} s_main={s_main:.2f}",
              flush=True)
    R = np.array(table)
    np.savetxt(ROOT / "results" / f"chirikov_dense{SUF7}.txt", R, fmt="%.6g", header="E a kappa rho_loop s_max s_main")
    plot(R)


def first_cross(E, s, thr):
    i = np.nonzero((s[:-1] < thr) & (s[1:] >= thr))[0]
    return E[i[0]] + (thr - s[i[0]]) * (E[i[0] + 1] - E[i[0]]) / (s[i[0] + 1] - s[i[0]]) if len(i) else np.nan


def plot(R):
    ps.use()
    reg = np.loadtxt(ROOT / "results" / "regular_fraction_hh.txt")
    chaos = lambda E: np.interp(E, reg[:, 0], 1 - reg[:, 1])
    T = np.loadtxt(ROOT / "results" / f"chirikov_overlap{SUF7}.txt")
    fig, ax = plt.subplots(1, 2, figsize=(15, 5.6), layout="constrained")
    a = ax[0]
    a.plot(R[:, 0], R[:, 4], "*--", color="C2", ms=10, lw=2, label="structural member: all resonances (s_max)")
    a.plot(R[:, 0], R[:, 5], "*:", color="C2", ms=8, lw=1.6, label="structural member: triple island + 1/5 (s_main)")
    a.plot(T[:, 0], T[:, 2], "s--", color="C3", label="plain Toda: all resonances (s_max)")
    a.plot(T[:, 0], T[:, 3], "s:", color="C3", lw=1.6, label="plain Toda: triple island + 1/5 (s_main)")
    a.axhline(1, color="k", lw=0.8); a.axhline(2 / 3, color="k", lw=0.8, ls=":")
    a.text(0.1515, 1.02, "s = 1", ha="right", fontsize=8.5); a.text(0.1515, 0.69, "s = 2/3", ha="right", fontsize=8.5)
    a.set(xlabel="HH energy E", ylabel="Chirikov overlap parameter s (1st-order PT)",
          title="(a) Predicted overlap s vs HH energy E", xlim=(0.08, 0.152))
    t = a.twinx()
    t.fill_between(reg[:, 0], 0, 1 - reg[:, 1], color="0.6", alpha=0.25)
    t.set_ylim(0, 1); t.set_ylabel("HH chaotic fraction of the section (grey, numerical)"); t.grid(False)
    a.set_zorder(t.get_zorder() + 1); a.patch.set_visible(False)
    a.legend(fontsize=8.5, loc="upper left")
    b = ax[1]
    for (E, s, lab, st) in [(R[:, 0], R[:, 4], "structural member, s_max", dict(color="C2", marker="*", ms=10, ls="--")),
                            (R[:, 0], R[:, 5], "structural member, s_main", dict(color="C2", marker="*", ls=":")),
                            (T[:, 0], T[:, 2], "plain Toda, s_max", dict(color="C3", marker="s", ls="--")),
                            (T[:, 0], T[:, 3], "plain Toda, s_main", dict(color="C3", marker="s", ls=":"))]:
        m = E <= 0.152
        b.plot(s[m], chaos(E[m]), label=lab, **st)
    b.axvspan(2 / 3, 1, color="0.85", zorder=0, label="Chirikov range 2/3 ≤ s ≤ 1")
    b.set(xlabel="predicted overlap s (1st-order PT)", ylabel="HH chaotic fraction at the same E (numerical)",
          title="(b) Effective threshold: HH's chaos against the predicted overlap", ylim=(-0.02, 1))
    b.legend(fontsize=8.5, loc="lower right")
    fig.suptitle("Chaos onset in Hénon–Heiles from first-order resonance overlap, dense grid of HH energies",
                 fontsize=12)
    fig.savefig(ps.figpath(f"chirikov_dense{SUF7}.png"))
    Ed = np.linspace(R[0, 0], R[-1, 0], 400)
    for name, E, s in (("structural s_max", R[:, 0], R[:, 4]), ("structural s_main", R[:, 0], R[:, 5]),
                       ("Toda s_max", T[:, 0], T[:, 2]), ("Toda s_main", T[:, 0], T[:, 3])):
        sd = np.interp(Ed, E, s)
        thr = [np.interp(np.interp(f, chaos(Ed), Ed), Ed, sd) for f in (0.1, 0.3, 0.5)]
        print(f"{name:18s}: s=2/3 at E={first_cross(E, s, 2 / 3):.4f}, s=1 at E={first_cross(E, s, 1):.4f}; "
              f"s when HH is 10/30/50% chaotic = {thr[0]:.2f} / {thr[1]:.2f} / {thr[2]:.2f}")


if __name__ == "__main__":
    if "--plot" in sys.argv:
        plot(np.loadtxt(ROOT / "results" / f"chirikov_dense{SUF7}.txt"))
    else:
        main()

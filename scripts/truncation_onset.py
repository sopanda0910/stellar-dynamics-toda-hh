"""Item 5, continued: how many Toda terms does it take to suppress chaos?

Two experiments (complementing scripts/toda_to_hh.py):

 A. smooth truncation path HH -> N=4: continuous Taylor order
    s in [3, 4], Phi_s = Phi_HH + (s - 3) P_4  (P_4 = Toda's quartic term),
    at E = 0.125, 0.15, 0.163.
 B. onset energy vs order: chaotic fraction vs E for N = 3 (HH), 4, 5, 6, 8.
    Even N are bound at every E; N=5 escapes at E = 0.359.

Unifying test: is chaos set only by how far the potential is from Toda?
For each (potential, E): delta = max |Phi - Phi_Toda| / E on the
equipotential Phi = E. Chaotic fraction vs delta for every path (mixing,
fractional order, truncation) on one plot.

Writes results/truncation_onset.txt, figures/toda_to_hh_order.png

Usage:
  python scripts/truncation_onset.py              full run (14 worker processes;
                                                  chaos maps reused from the cache)
  python scripts/truncation_onset.py --plot-only  redraw the figure from
                                                  results/truncation_onset.txt (seconds)
Documentation: docs/sections/toda_to_hh.md
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from todahh.family import register, name_trunc, name_order, escape_energy  # noqa: E402
from todahh.potentials import POTENTIALS, phi_toda  # noqa: E402
from todahh.grid import chaos_map_cached  # noqa: E402
from todahh import fastint  # noqa: E402
from toda_to_hh import metrics, pot_name, LAMS, _zero_band  # noqa: E402
from todahh import plotstyle as ps  # noqa: E402

N_MAP, T_MAP = 100, 3000.0
S_PATH = list(np.round(np.arange(3.0, 4.0001, 0.1), 2))
S_ENERGIES = [0.125, 0.15, 0.163]
E_SCAN = {
    3: [0.1, 0.11, 0.12, 0.13, 0.14, 0.15, 0.163],
    4: [0.15, 0.2, 0.3, 0.4, 0.55, 0.75, 1.0],
    5: [0.2, 0.25, 0.3, 0.33, 0.35],
    6: [0.2, 0.3, 0.45, 0.65, 0.9, 1.2],
    8: [0.3, 0.6, 1.0, 1.5],
}
MIX_ENERGIES = [1 / 12, 0.125, 0.15, 0.163]


def name_for(kind, p):
    if kind == "order":
        return "hh" if abs(p - 3) < 1e-9 else name_trunc(4) if abs(p - 4) < 1e-9 else name_order(p)
    if kind == "trunc":
        return "hh" if p == 3 else name_trunc(p)
    return pot_name("mix", p)


def get_map(E, name):
    if name not in ("toda", "hh"):
        register(name)
    fastint.R_ESCAPE = 2.0 if name == "hh" else 4.0   # bound potentials reach further at high E
    return chaos_map_cached(E, pot=name, n=N_MAP, t_end=T_MAP)


def work(task):
    E, kind, p = task
    name = name_for(kind, p)
    cm = get_map(E, name)
    frac, lam, slow = metrics(cm)
    print(f"E={E:.4f} {name:9s} chaotic={frac:.4f} lambda={lam:.4f} max dE={cm['max_dE']:.1e}", flush=True)
    return dict(E=E, kind=kind, p=p, name=name, chaotic=frac, lam=lam)


def delta_toda(name, E, n_phi=720):
    """max |Phi - Phi_Toda| / E on the equipotential Phi = E (first crossing
    along each ray from the origin)."""
    if name not in ("toda", "hh"):
        register(name)
    phi = POTENTIALS[name][0]
    out = 0.0
    for a in np.linspace(0, 2 * np.pi, n_phi, endpoint=False):
        c, s = np.cos(a), np.sin(a)
        f = lambda r: phi(r * c, r * s) - E
        rs = np.linspace(1e-3, 3.0, 600)
        v = f(rs)
        k = np.nonzero(v > 0)[0]
        if not len(k):
            continue
        r = brentq(f, rs[k[0] - 1], rs[k[0]])
        out = max(out, abs(phi(r * c, r * s) - phi_toda(r * c, r * s)) / E)
    return out


def tasks():
    t = [(E, "order", s) for E in S_ENERGIES for s in S_PATH]
    t += [(E, "trunc", N) for N, Es in E_SCAN.items() for E in Es]
    return t


def load_results(path=ROOT / "results" / "truncation_onset.txt"):
    """Read results/truncation_onset.txt back into (res, mix) as main() makes them."""
    res, mix = [], []
    for line in open(path, encoding="utf-8"):
        if line.startswith("#") or not line.strip():
            continue
        E, kind, p, name, frac, lam, delta = line.split()
        E = float(E)
        if abs(E - 1 / 12) < 1e-4:
            E = 1 / 12
        p = int(p) if kind == "trunc" else float(p)
        r = dict(E=E, kind=kind, p=p, name=name, chaotic=float(frac), lam=float(lam),
                 delta=float(delta))
        (mix if kind == "mix" else res).append(r)
    return res, mix


def main():
    if "--plot-only" in sys.argv:
        plot(*load_results())
        return
    from multiprocessing import Pool
    with Pool(14) as pool:
        res = pool.map(work, tasks(), chunksize=1)
        mix = pool.map(work, [(E, "mix", l) for E in MIX_ENERGIES for l in LAMS], chunksize=1)
    allres = res + mix
    for r in allres:
        r["delta"] = delta_toda(r["name"], r["E"])
    with open(ROOT / "results" / "truncation_onset.txt", "w") as f:
        f.write("# E kind param potential chaotic_fraction lambda_sea delta_toda\n")
        for r in allres:
            f.write(f"{r['E']:.5f} {r['kind']} {r['p']} {r['name']} {r['chaotic']:.5f} "
                    f"{r['lam']:.5f} {r['delta']:.5f}\n")
    plot(res, mix)


FLOOR = 3e-5          # exact zeros are drawn here on log axes (1 pixel of a 100² map ≈ 1.3e-4)
N_COLOR = {3: "k", 4: "C0", 5: "C2", 6: "C1", 8: "C3"}
E_MARK = {0.125: "s", 0.15: "^", 0.163: "D"}


def plot(res, mix):
    ps.use()
    fig, ax = plt.subplots(1, 3, figsize=(18.5, 6.4), layout="constrained")

    # (a) smooth truncation path HH -> N = 4
    a = ax[0]
    for E in S_ENERGIES:
        rr = sorted([r for r in res if r["kind"] == "order" and r["E"] == E], key=lambda r: r["p"])
        a.plot([r["p"] for r in rr], [r["chaotic"] for r in rr], marker=E_MARK[E], ms=5,
               color=ps.energy_color(E), label=f"E = {E:.3f}")
    a.set(xlabel="fractional Taylor order s   (Φ_s = Φ_HH + (s − 3)·P₄,  P₄ = r⁴/2 = Toda's quartic term)",
          ylabel="chaotic fraction of the section",
          title="(a) Sliding Toda's quartic term into HH: how much of it kills the chaos?")
    a.set_xticks([3, 3.2, 3.4, 3.6, 3.8, 4.0])
    a.set_xticklabels(["3\n(HH)", "3.2", "3.4", "3.6", "3.8", "4\n(N = 4)"])
    a.legend(title="energy (colour)", loc="upper right")
    a.text(0.97, 0.62, "10% of r⁴/2 (s = 3.1) removes 1/3–3/4 of the chaos;\n"
           "s ≥ 3.4: no chaotic pixel at any of these E.\n"
           "r⁴/2 is isotropic: it adds a central (integrable)\n"
           "piece that outgrows HH's r³ sin3θ at large r.",
           transform=a.transAxes, ha="right", va="top", fontsize=8.5, color="0.25")

    # (b) chaotic fraction vs E for each truncation order
    a = ax[1]
    for N, Es in E_SCAN.items():
        rr = sorted([r for r in res if r["kind"] == "trunc" and r["p"] == N], key=lambda r: r["E"])
        a.plot([r["E"] for r in rr], [r["chaotic"] for r in rr], marker="s", ms=5, color=N_COLOR[N],
               label=f"N = {N}" + ("  (HH)" if N == 3 else "  (bounded; regular up to E = 1)" if N == 4
                                  else "  (bounded)" if N % 2 == 0 else "  (escapes)"))
    for N, e_esc, txt in [(3, 1 / 6, "HH (N = 3) escape\nE = 1/6"),
                          (5, escape_energy(name_trunc(5)), "N = 5 escape\nE = 0.359")]:
        a.axvline(e_esc, color=N_COLOR[N], ls=":", lw=1.2)
        a.text(e_esc * 1.03, 0.97 if N == 3 else 0.2, txt, color=N_COLOR[N], fontsize=8, va="top",
               transform=a.get_xaxis_transform())
    a.set_xscale("log")
    a.set_xticks([0.1, 0.2, 0.3, 0.5, 1.0, 1.5])
    a.set_xticklabels(["0.1", "0.2", "0.3", "0.5", "1", "1.5"])
    a.set(xlabel="energy E  (log scale)", ylabel="chaotic fraction of the section",
          title="(b) Chaos vs energy for each Taylor order N of Toda's exponentials")
    a.set_ylim(-0.03, 1.2)
    a.legend(title="Taylor order (colour)", loc="upper right")

    # (c) collapse test: chaotic fraction vs distance from Toda
    a = ax[2]
    _zero_band(a)
    groups = [("mix", "o", "tab:gray", "mixing  Φ_Toda + λ(Φ_HH − Φ_Toda),  E ≤ 0.163"),
              ("order", "^", "tab:purple", "fractional order s ∈ [3, 4],  E = 0.125–0.163")]
    for kind, m, c, lab in groups:
        rr = [r for r in res + mix if r["kind"] == kind]
        d = np.array([r["delta"] for r in rr])
        f = np.array([r["chaotic"] for r in rr])
        a.plot(d[f > 0], f[f > 0], m, color=c, ms=5.5, alpha=0.75, ls="none", label=lab)
        a.plot(d[f == 0], np.full((f == 0).sum(), FLOOR), m, color=c, mfc="none", ms=5.5, alpha=0.6,
               ls="none")
    for N in E_SCAN:
        rr = [r for r in res if r["kind"] == "trunc" and r["p"] == N]
        d = np.array([r["delta"] for r in rr])
        f = np.array([r["chaotic"] for r in rr])
        a.plot(d, np.where(f > 0, f, FLOOR), "s", color=N_COLOR[N], ms=6.5, mec="k", mew=0.5,
               ls="none", label=f"truncation N = {N}" + ("  (= HH, also a mixing point)" if N == 3 else ""))
    a.set_xscale("log")
    a.set(xlabel="δ = max |Φ − Φ_Toda| / E on the equipotential Φ = E   (relative distance from Toda)",
          ylabel="chaotic fraction of the section\n(log scale; grey band = exactly 0)",
          title="(c) Is chaos set only by the distance δ from Toda?")
    a.set_xlim(2.5e-3, 2.5)
    a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2, fontsize=7.8)
    a.text(0.02, 0.98, "Mixing and fractional-order points (same shape as\n"
           "HH, different strength) fall on one curve: yes.\n"
           "Truncations N ≥ 5 at high E are chaotic at much\n"
           "smaller δ, while N = 4 stays regular up to δ ≈ 0.46:\n"
           "no. The shape of Φ − Φ_Toda (anisotropic vs\n"
           "central) matters, not only its size.\n"
           "Hollow / at 0: no chaotic pixel.",
           transform=a.transAxes, ha="left", va="top", fontsize=8.2, color="0.2",
           bbox=dict(fc="white", ec="0.8", alpha=0.9))
    fig.suptitle("How many terms of Toda's Taylor series does it take to suppress Hénon–Heiles chaos, "
                 "and is the chaos set by the distance from Toda alone?\n"
                 f"SALI chaos maps of the x = 0 section, {N_MAP}×{N_MAP} initial conditions, "
                 f"T = {T_MAP:g}", fontsize=12)
    fig.savefig(ROOT / "figures" / "toda_to_hh_order.png", dpi=125)
    plt.close(fig)


if __name__ == "__main__":
    main()

"""Stand-alone comparison: Henon-Heiles vs Henon-Heiles + r^4/2.

Adding Toda's quartic term r^4/2 to HH (= Toda's exponentials cut at Taylor
order N = 4) removes the chaos. Left: SALI section maps of both potentials at
the same three energies. Right: chaotic fraction vs energy for both.

Uses the chaos maps cached by scripts/truncation_onset.py and the numbers in
results/truncation_onset.txt; no new integrations if those exist.

Writes figures/05_origin_of_chaos/quartic_comparison.png

Usage:
  python scripts/quartic_comparison.py
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from todahh import plotstyle as ps  # noqa: E402
from todahh.family import name_trunc  # noqa: E402
from truncation_onset import get_map, load_results, N_MAP, T_MAP  # noqa: E402
from toda_to_hh import metrics  # noqa: E402

ENERGIES = [0.125, 0.15, 0.163]
POTS = [("hh", "Hénon–Heiles", "k"), (name_trunc(4), "HH + r⁴/2", "C0")]
LEG = {"hh": "Hénon–Heiles (numerical orbits)", name_trunc(4): "HH + r⁴/2 (numerical orbits)"}


def main():
    ps.use()
    fig = plt.figure(figsize=(15, 7.2), layout="constrained")
    sub = fig.subfigures(1, 2, width_ratios=[3, 1.55])
    ax = sub[0].subplots(2, 3)

    im = None
    for c, E in enumerate(ENERGIES):
        cms = [get_map(E, name) for name, *_ in POTS]
        y0 = min(cm["Y"].min() for cm in cms)
        y1 = max(cm["Y"].max() for cm in cms)
        p1 = max(cm["PY"].max() for cm in cms)
        for r, ((name, label, _), cm) in enumerate(zip(POTS, cms)):
            a = ax[r, c]
            im = ps.sali_image(a, cm)
            a.set_xlim(y0, y1)
            a.set_ylim(-p1, p1)
            a.grid(False)
            frac = metrics(cm)[0]
            fs = f"{frac:.0%}" if frac >= 0.01 or frac == 0 else "<1%"
            a.set_title(f"{label},  E = {E:g}\n{fs} chaotic", fontsize=10)
            a.set_xlabel("y" if r == 1 else "")
            a.set_ylabel("p_y" if c == 0 else "")
    ps.sali_colorbar(sub[0], im, ax, shrink=0.6, aspect=30)

    # chaotic fraction vs energy, both potentials
    a = sub[1].subplots()
    res, _ = load_results()
    for N, (name, label, col) in zip([3, 4], POTS):
        rr = sorted([r for r in res if r["kind"] == "trunc" and r["p"] == N], key=lambda r: r["E"])
        a.plot([r["E"] for r in rr], [r["chaotic"] for r in rr], "s-", ms=6, color=col, label=LEG[name])
    a.axvline(1 / 6, color="k", ls=":", lw=1.2)
    a.text(1 / 6 * 1.04, 0.97, "HH escape\nE = 1/6", fontsize=8.5, va="top",
           transform=a.get_xaxis_transform())
    for E in ENERGIES:
        a.axvline(E, color="0.75", lw=0.8, zorder=0)
    a.set_xscale("log")
    a.set_xticks([0.1, 0.15, 0.2, 0.3, 0.5, 1.0])
    a.set_xticklabels(["0.1", "0.15", "0.2", "0.3", "0.5", "1"])
    a.set_ylim(-0.03, 1.05)
    a.set(xlabel="energy E of the potential  (log scale)", ylabel="chaotic fraction of the section",
          title="Chaotic fraction vs energy\n(grey lines: energies of the maps)")
    a.legend(loc="center right")

    fig.suptitle("Does adding Toda's quartic term r⁴/2 to Hénon–Heiles remove the chaos?   "
                 "Φ_HH = r²/2 + (r³/3) sin3θ  vs  Φ_HH + r⁴/2\n"
                 "numerical orbits: log₁₀ SALI on the section x = 0, p_x > 0 (black = chaotic), "
                 f"{N_MAP}×{N_MAP} launch points, t = {T_MAP:g}",
                 fontsize=12)
    out = ps.figpath("quartic_comparison.png")
    fig.savefig(out, dpi=130)
    print("wrote", out)


if __name__ == "__main__":
    main()

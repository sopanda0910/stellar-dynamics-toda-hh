"""Side-by-side x=0 surfaces of section (y, py) for Toda and HH.

Question: how does the Hénon–Heiles section differ from that of the integrable
Toda potential it approximates (Phi_HH = Phi_Toda to third order in r)?

Each panel shows 14 orbits launched on the line p_y = 0 of the section
x = 0, p_x > 0, evenly spaced across the allowed y range, integrated with
DOP853 (rtol 1e-11) to t = 1500 (~240 section crossings each). Each orbit is
coloured by the value of Hénon's (1974) Toda integral I at its launch point:
in Toda I is conserved and labels the invariant torus (I = 0 is the resonant
torus that HH breaks into the triple-orbit islands); in HH I is not conserved
and the colour is only a label of where the orbit started.

The section points are cached in results/sos_compare_E<E>.npz (computing them
takes ~5 s per orbit); --recompute ignores the cache.

Usage:  python scripts/sos_compare.py [E1 E2 ...] [--recompute]  (default 0.05 0.0833)
Writes figures/sos_compare.png
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh import phi_toda, phi_hh, sos_points, henon_integral, start_on_x0  # noqa: E402
from todahh import plotstyle as ps  # noqa: E402

PHI = {"toda": phi_toda, "hh": phi_hh}
NAME = {"toda": "Toda (integrable)", "hh": "Hénon–Heiles"}
T_END = 1500.0


def launch_grid(E, phi, n=14):
    """Launch points along py=0 on x=0, spanning the allowed y range."""
    ys = np.linspace(-0.6, 0.9, 4000)
    ok = ys[phi(0.0, ys) < E]
    return np.linspace(ok.min(), ok.max(), n + 2)[1:-1]


def section_data(E, pot, recompute=False):
    """[(y0, I0, y_points, py_points), ...] for the launch grid, cached."""
    f = ROOT / "results" / f"sos_compare_{pot}_E{E:.5f}.npz"
    if f.exists() and not recompute:
        d = np.load(f)
        return [(d["y0"][k], d["I0"][k], d[f"ys{k}"], d[f"pys{k}"]) for k in range(len(d["y0"]))]
    out = []
    for y0 in launch_grid(E, PHI[pot]):
        y, py = sos_points(E, y0, 0.0, t_end=T_END, pot=pot)
        I0 = henon_integral(start_on_x0(E, y0, 0.0, PHI[pot]))
        out.append((y0, I0, y, py))
    np.savez_compressed(f, y0=[o[0] for o in out], I0=[o[1] for o in out],
                        **{f"ys{k}": o[2] for k, o in enumerate(out)},
                        **{f"pys{k}": o[3] for k, o in enumerate(out)})
    return out


def main(energies, recompute=False):
    ps.use()
    fig, axes = plt.subplots(len(energies), 2, figsize=(12.5, 5.3 * len(energies)),
                             squeeze=False)
    # diverging blue - grey - red: the I = 0 orbits stay visible on a white background
    cmap = mpl.colors.LinearSegmentedColormap.from_list(
        "I", ["#1a3f99", "#4f86d8", "#8c8c8c", "#e0704f", "#a50f15"])
    for row, E in enumerate(energies):
        data = {pot: section_data(E, pot, recompute) for pot in ("toda", "hh")}
        Imax = max(abs(o[1]) for pot in data for o in data[pot])
        norm = mpl.colors.Normalize(-Imax, Imax)
        for col, pot in enumerate(("toda", "hh")):
            ax = axes[row, col]
            for y0, I0, y, py in data[pot]:
                ax.plot(y, py, ".", ms=1.6, color=cmap(norm(I0)), rasterized=True)
                ax.plot(y0, 0.0, "^", ms=4, color=cmap(norm(I0)), mec="k", mew=0.4)
            yy = np.linspace(-0.6, 0.9, 2000)
            ke = 2 * (E - PHI[pot](0.0, yy))
            ok = ke > 0
            ax.plot(yy[ok], np.sqrt(ke[ok]), color="0.6", lw=0.8)
            ax.plot(yy[ok], -np.sqrt(ke[ok]), color="0.6", lw=0.8)
            ax.set_title(f"{NAME[pot]},  E = {E:.4g}")
            ax.set_xlabel(ps.SECTION_Y)
            ax.set_ylabel("p_y  (momentum along y)")
            ax.set_aspect("equal")
        cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), ax=axes[row].tolist(),
                          shrink=0.85, pad=0.02)
        cb.set_label("Hénon's Toda integral I at the launch point\n"
                     "(I = 0: Toda's resonant torus; ±I_max: the two loop orbits)")
    # explanatory notes below the panels (kept off the data)
    fig.text(0.06, -0.005,
             "How to read: each colour is one orbit; ▲ = its launch point on p_y = 0; grey curve = edge "
             "of the allowed region, p_y² = 2[E − Φ(0, y)].\n"
             "Toda (left): every orbit stays on one smooth closed curve (an invariant torus). Nested "
             "ovals on the right: orbits around the loop orbit\n"
             "circulating one way; small oval on the left: around the opposite-sense loop; crescents "
             "between: the tori in between (grey ≈ I = 0).\n"
             "HH (right): most curves survive (KAM) but are deformed. The new structure near I = 0 — "
             "islands around the stable triple orbits at\n"
             "(0, ±0.20), bounded by a thin chaotic separatrix through the unstable triple orbits — lies "
             "between these launch points and is seen\n"
             "properly in chaos_maps_hh.png. In HH the colour is only a label of the launch point "
             "(I is not conserved). Rings that look dashed\n"
             "are tori with near-rational rotation number not yet filled in by t = 1500 (Toda has them "
             "too), not by themselves island chains.",
             fontsize=8.6, va="top", ha="left")
    fig.suptitle("How does the Hénon–Heiles surface of section differ from that of the integrable "
                 "Toda potential?\nSection x = 0, p_x > 0; 14 orbits per panel, each followed "
                 f"to t = {T_END:g}", fontsize=12)
    out = ROOT / "figures" / "sos_compare.png"
    out.parent.mkdir(exist_ok=True)
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print("wrote", out)


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    main([float(a) for a in args] or [0.05, 1 / 12], recompute="--recompute" in sys.argv)

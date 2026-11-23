"""Phase 1 demo: HH chaos maps + periodic orbits + regular fraction vs E.

Writes
  figures/chaos_maps_hh.png        log10 SALI over the section, period-1 orbits marked
  figures/regular_fraction_hh.png  regular area fraction vs E, two integration times
  figures/periodic_orbits_hh.png   period-1 orbits in (x, y) at E = 1/8
  results/chaos_maps_hh.npz        the raw grids
"""
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh.grid import chaos_map                    # noqa: E402
from todahh.periodic import scan_periodic, orbit_points  # noqa: E402
from todahh.potentials import phi_hh                 # noqa: E402

FIG = ROOT / "figures"; FIG.mkdir(exist_ok=True)
RES = ROOT / "results"; RES.mkdir(exist_ok=True)

MAP_E = [1 / 12, 1 / 10, 1 / 8, 0.14, 1 / 6.5]
N_GRID, T_MAP = 110, 2000.0


def chaos_maps():
    fig, axes = plt.subplots(1, len(MAP_E), figsize=(4.2 * len(MAP_E), 4.4))
    store = {}
    for ax, E in zip(axes, MAP_E):
        t0 = time.time()
        r = chaos_map(E, "hh", n=N_GRID, t_end=T_MAP)
        pos = scan_periodic(E, "hh", n=1, grid=15, threshold=0.03, max_seeds=25)
        print(f"E={E:.4f} regular={r['regular_fraction']:.3f} "
              f"maxdE={r['max_dE']:.1e} periodic={len(pos)} {time.time() - t0:.0f}s",
              flush=True)
        im = ax.pcolormesh(r["Y"], r["PY"], r["log_sali"], vmin=-12, vmax=0,
                           cmap="magma", shading="auto")
        for po in pos:
            mk = "o" if po.stable else "x"
            ax.plot(*po.z, mk, color="cyan", ms=7, mew=2, mfc="none")
        ax.set_title(f"E = {E:.4f}   regular {r['regular_fraction']:.0%}")
        ax.set_xlabel("y"); ax.set_aspect("equal")
        store[f"E{E:.5f}"] = np.stack([r["Y"], r["PY"], r["log_sali"], r["mlce"]])
    axes[0].set_ylabel("p_y")
    fig.colorbar(im, ax=axes, label="log10 SALI_min  (dark = chaotic)", shrink=0.8)
    fig.suptitle(f"Hénon–Heiles, section x=0, p_x>0.  o stable, x unstable period-1 orbits."
                 f"  T={T_MAP:g}")
    fig.savefig(FIG / "chaos_maps_hh.png", dpi=120, bbox_inches="tight")
    np.savez_compressed(RES / "chaos_maps_hh.npz", **store)


def regular_fraction():
    Es = np.linspace(0.06, 1 / 6 - 0.002, 14)
    fig, ax = plt.subplots(figsize=(6, 4))
    for T in (500.0, 3000.0):
        fr = []
        for E in Es:
            fr.append(chaos_map(E, "hh", n=60, t_end=T)["regular_fraction"])
            print(f"  T={T:g} E={E:.4f} regular={fr[-1]:.3f}", flush=True)
        ax.plot(Es, fr, "o-", label=f"T = {T:g}")
    ax.axvline(1 / 6, color="k", lw=0.8, ls="--")
    ax.set_xlabel("E"); ax.set_ylabel("regular fraction of section area")
    ax.set_title("Hénon–Heiles: regular area vs energy")
    ax.legend()
    fig.savefig(FIG / "regular_fraction_hh.png", dpi=130, bbox_inches="tight")
    np.savetxt(RES / "regular_fraction_hh.txt", np.column_stack([Es, fr]),
               header="E regular_fraction(T=3000)")


def periodic_orbit_shapes(E=1 / 8):
    pos = scan_periodic(E, "hh", n=1, grid=15, threshold=0.03, max_seeds=25)
    fig, ax = plt.subplots(figsize=(5.5, 5.5))
    xs = np.linspace(-1, 1, 400)
    X, Yg = np.meshgrid(xs, xs)
    ax.contour(X, Yg, phi_hh(X, Yg), levels=[E, 1 / 6], colors=["0.5", "0.8"])
    for po in pos:
        w = orbit_points(po)
        ax.plot(w[0], w[1], "-" if po.stable else "--",
                label=f"{po.kind}, T={po.T:.3f}, R={po.residue:.3f}")
        print(po)
    ax.set_aspect("equal"); ax.set_xlim(-0.6, 0.6); ax.set_ylim(-0.5, 0.7)
    ax.set_xlabel("x"); ax.set_ylabel("y")
    ax.set_title(f"HH period-1 orbits crossing x=0, E={E:.4f}")
    ax.legend(fontsize=7, loc="lower right")
    fig.savefig(FIG / "periodic_orbits_hh.png", dpi=130, bbox_inches="tight")


if __name__ == "__main__":
    which = sys.argv[1:] or ["maps", "fraction", "orbits"]
    if "orbits" in which:
        periodic_orbit_shapes()
    if "maps" in which:
        chaos_maps()
    if "fraction" in which:
        regular_fraction()

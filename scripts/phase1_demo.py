"""Phase 1 demo: HH chaos maps + periodic orbits + regular fraction vs E.

Questions answered
  * Where on the surface of section is Hénon–Heiles chaotic, and how does
    that change with energy?                       -> chaos_maps_hh.png
  * What fraction of the section is regular, vs E, and how much does the
    answer depend on integration time (stickiness)? -> regular_fraction_hh.png
  * What do the period-1 orbits (island centres / X-points) look like in
    configuration space?                            -> periodic_orbits_hh.png

Computation and plotting are separated. Every expensive result is cached in
results/ and re-used, so re-running the script only redraws the figures:

  results/chaos_maps_hh.npz            log10 SALI and mLCE grids, 110x110, T=2000
                                       (key E<E:.5f> -> stack [Y, PY, log_sali, mlce])
  results/periodic_scan_hh.txt         period-1 orbits found by scan_periodic at
                                       each map energy (E y py T residue)
  results/regular_fraction_hh.txt      regular fraction vs E, 60x60 grid, T=3000
  results/regular_fraction_hh_T500.txt the same with T=500

Usage
  python scripts/phase1_demo.py [maps] [fraction] [orbits] [--recompute]
With no names all three figures are drawn. --recompute ignores the caches
(chaos maps ~1 min per energy per 1e4 orbits; the T=3000 fraction curve ~15 min).

Writes figures/chaos_maps_hh.png, regular_fraction_hh.png, periodic_orbits_hh.png
"""
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh.grid import chaos_map                    # noqa: E402
from todahh.periodic import scan_periodic, orbit_points, PeriodicOrbit, PARABOLIC_TOL  # noqa: E402
from todahh.potentials import phi_hh                 # noqa: E402
from todahh import plotstyle as ps                   # noqa: E402

FIG = ROOT / "figures"; FIG.mkdir(exist_ok=True)
RES = ROOT / "results"; RES.mkdir(exist_ok=True)

MAP_E = [1 / 12, 1 / 10, 1 / 8, 0.14, 1 / 6.5]
MAP_E_NAME = {1 / 12: "1/12", 1 / 10: "1/10", 1 / 8: "1/8", 0.14: "0.14", 1 / 6.5: "1/6.5"}
N_GRID, T_MAP = 110, 2000.0
FRAC_E = np.linspace(0.06, 1 / 6 - 0.002, 14)
FRAC_N = 60
FRAC_T = (500.0, 3000.0)
SCAN_KW = dict(n=1, grid=15, threshold=0.03, max_seeds=25)

F_MAPS = RES / "chaos_maps_hh.npz"
F_SCAN = RES / "periodic_scan_hh.txt"
F_FRAC = {3000.0: RES / "regular_fraction_hh.txt", 500.0: RES / "regular_fraction_hh_T500.txt"}

RECOMPUTE = "--recompute" in sys.argv

# names of the period-1 families (same numbering as results/periodic_families_hh.txt)
FAMILY_NAME = {0: "loop orbit", 1: "unstable triple (3 curved orbits)",
               2: "stable triple (3 straight 'line' orbits)"}
FAMILY_COLOR = {0: "tab:blue", 1: "tab:red", 2: "tab:green"}


# ---------------------------------------------------------------- computation
def compute_maps():
    """SALI maps at MAP_E (110x110 grid, T=2000) -> results/chaos_maps_hh.npz."""
    store = {}
    for E in MAP_E:
        t0 = time.time()
        r = chaos_map(E, "hh", n=N_GRID, t_end=T_MAP)
        print(f"E={E:.4f} regular={r['regular_fraction']:.3f} maxdE={r['max_dE']:.1e} "
              f"{time.time() - t0:.0f}s", flush=True)
        store[f"E{E:.5f}"] = np.stack([r["Y"], r["PY"], r["log_sali"], r["mlce"]])
    np.savez_compressed(F_MAPS, **store)


def compute_scan():
    """Period-1 orbits at each MAP_E by grid seeding + Newton -> periodic_scan_hh.txt."""
    rows = []
    for E in MAP_E:
        t0 = time.time()
        pos = scan_periodic(E, "hh", **SCAN_KW)
        print(f"E={E:.4f}: {len(pos)} period-1 orbits, {time.time() - t0:.0f}s", flush=True)
        rows += [(E, po.z[0], po.z[1], po.T, po.residue) for po in pos]
    np.savetxt(F_SCAN, np.array(rows), fmt="%.9f",
               header="period-1 orbits of HH from scan_periodic(grid=15, threshold=0.03, "
                      "max_seeds=25)\nE y py T residue  (section x=0, p_x>0; "
                      "residue R=(2-Tr M)/4)")


def compute_fraction(T):
    fr = []
    for E in FRAC_E:
        fr.append(chaos_map(E, "hh", n=FRAC_N, t_end=T)["regular_fraction"])
        print(f"  T={T:g} E={E:.4f} regular={fr[-1]:.3f}", flush=True)
    np.savetxt(F_FRAC[T], np.column_stack([FRAC_E, fr]),
               header=f"E regular_fraction(T={T:g})  [{FRAC_N}x{FRAC_N} grid on x=0, p_x>0]")


# ---------------------------------------------------------------- loading
def load_maps():
    if RECOMPUTE or not F_MAPS.exists():
        compute_maps()
    d = np.load(F_MAPS)
    out = {}
    for E in MAP_E:
        Y, PY, ls, ml = d[f"E{E:.5f}"]
        mask = np.isfinite(ls)
        # chaotic <=> SALI_min < 1e-8 (todahh.fastint.SALI_CHAOS); each grid point is an
        # equal area of the (y, p_y) plane, so the point fraction is the area fraction
        reg = 1.0 - np.mean(ls[mask] < ps.SALI_THRESHOLD)
        out[E] = {"Y": Y, "PY": PY, "log_sali": ls, "mlce": ml, "mask": mask,
                  "regular_fraction": reg}
    return out


def load_scan():
    if RECOMPUTE or not F_SCAN.exists():
        compute_scan()
    tab = np.atleast_2d(np.loadtxt(F_SCAN))
    out = {E: [] for E in MAP_E}
    for E, y, py, T, R in tab:
        Ekey = min(MAP_E, key=lambda e: abs(e - E))
        out[Ekey].append(PeriodicOrbit(np.array([y, py]), E, 1, T, R, None, "hh"))
    return out


def load_fraction(T):
    if RECOMPUTE or not F_FRAC[T].exists():
        compute_fraction(T)
    return np.loadtxt(F_FRAC[T]).T


def family_of(po):
    """Which period-1 family (0 loop, 1 unstable triple, 2 stable triple) an orbit
    belongs to: the family whose period at this E (from the continuation table
    results/periodic_families_hh.txt) is closest. The three periods differ by >= 0.4."""
    tab = np.loadtxt(RES / "periodic_families_hh.txt")
    best, dT = None, np.inf
    for k in (0, 1, 2):
        f = tab[tab[:, 0] == k]
        Tk = np.interp(po.E, f[:, 1], f[:, 4])
        if abs(Tk - po.T) < dT:
            best, dT = k, abs(Tk - po.T)
    return best if dT < 0.1 else None


# ---------------------------------------------------------------- figures
_halo = [pe.withStroke(linewidth=3.5, foreground="k")]


def _mark_orbits(ax, pos):
    for po in pos:
        if po.stable:
            ax.plot(*po.z, "o", ms=9, mew=2, mfc="none", mec="cyan", path_effects=_halo)
        else:
            ax.plot(*po.z, "x", ms=9, mew=2.2, color="cyan", path_effects=_halo)


def chaos_maps():
    maps, scan = load_maps(), load_scan()
    ps.use()
    fig = plt.figure(figsize=(15.5, 10.2))
    gs = fig.add_gridspec(2, 4, width_ratios=[1, 1, 1, 0.045], wspace=0.32, hspace=0.28,
                          top=0.92)
    axes = [fig.add_subplot(gs[i, j]) for i in range(2) for j in range(3)]
    cax = fig.add_subplot(gs[:, 3])
    for ax, E in zip(axes, MAP_E):
        r = maps[E]
        im = ps.sali_image(ax, r)
        _mark_orbits(ax, scan[E])
        ax.set_aspect("equal"); ax.grid(False)
        name = MAP_E_NAME[E] + (f" = {E:.4f}" if "/" in MAP_E_NAME[E] else "")
        ax.set_title(f"E = {name}:  regular area {r['regular_fraction']:.0%}")
        ax.set_xlabel(ps.SECTION_Y)
        ax.set_ylabel("p_y  (momentum along y)")
        print(f"E={E:.4f} regular={r['regular_fraction']:.3f}  period-1 orbits: "
              + ", ".join(f"({po.z[0]:+.3f},{po.z[1]:+.3f}) R={po.residue:+.3f}" for po in scan[E]))
    ps.sali_colorbar(fig, im, None, cax=cax)

    # sixth panel: legend + how to read
    key = axes[5]; key.axis("off")
    handles = [
        Line2D([], [], ls="none", marker="s", ms=11, mfc=plt.get_cmap(ps.SALI_CMAP)(0.95), mec="0.5",
               label="pale: regular orbit (SALI stays O(1); lies on a torus)"),
        Line2D([], [], ls="none", marker="s", ms=11, mfc="k", mec="0.5",
               label="black: chaotic orbit (SALI < 10⁻⁸ by t = 2000)"),
        Line2D([], [], ls="none", marker="o", ms=9, mew=2, mfc="none", mec="cyan",
               path_effects=_halo, label="stable period-1 orbit, 0 < R < 1\n(centre of a regular island)"),
        Line2D([], [], ls="none", marker="x", ms=9, mew=2.2, color="cyan", path_effects=_halo,
               label="unstable period-1 orbit, R < 0 or R > 1\n(X-point; chaos starts here)"),
    ]
    key.legend(handles=handles, loc="upper left", frameon=False, fontsize=9,
               labelspacing=1.0, borderaxespad=0.0)
    key.text(0.0, 0.36,
             "Each pixel is one orbit launched on the section x = 0\n"
             "with p_x > 0 fixed by the energy E, integrated to t = 2000.\n"
             "Colour = log₁₀ of the minimum SALI reached.\n"
             "White outside the coloured region: energetically\n"
             "forbidden (p_y² > 2[E − Φ(0, y)]).\n\n"
             "Orbit markers: grid-seeded Newton search\n"
             "(scan_periodic); it misses some orbits at high E\n"
             "(see periodic_families_hh.png for the full families).\n"
             "R = Greene residue (2 − Tr M)/4 of the return map.",
             transform=key.transAxes, va="top", fontsize=9)
    fig.suptitle("Where is the Hénon–Heiles potential chaotic?  Chaos indicator SALI on the "
                 "surface of section x = 0, p_x > 0, at five energies (escape at E = 1/6)",
                 fontsize=12)
    fig.savefig(FIG / "chaos_maps_hh.png", dpi=120, bbox_inches="tight")
    plt.close(fig)


def regular_fraction():
    ps.use()
    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    style = {500.0: dict(marker="s", ls="--", color="0.55", mfc="white"),
             3000.0: dict(marker="o", ls="-", color="k")}
    lab = {500.0: "integration time T = 500", 3000.0: "integration time T = 3000"}
    data = {}
    for T in FRAC_T:
        Es, fr = load_fraction(T)
        data[T] = (Es, fr)
        ax.plot(Es, fr, label=lab[T], **style[T])
    Es = data[3000.0][0]
    ax.fill_between(Es, data[3000.0][1], data[500.0][1], color="tab:orange", alpha=0.25,
                    label="sticky chaotic orbits: still look regular\nat T = 500, flagged chaotic by T = 3000")
    ax.axvline(1 / 6, color="k", lw=0.9, ls=":")
    ax.text(1 / 6 - 0.0012, 0.55, "escape energy E = 1/6\n(HH saddle points)", rotation=90,
            ha="right", va="center", fontsize=8.5)
    for E in MAP_E:
        ax.axvline(E, color="tab:blue", lw=1.0, ls=(0, (4, 3)), alpha=0.7, zorder=0)
    ax.plot([], [], color="tab:blue", lw=1.0, ls=(0, (4, 3)), alpha=0.7,
            label="energies of the maps in chaos_maps_hh.png")
    ax.set_xlim(0.055, 0.172); ax.set_ylim(-0.02, 1.04)
    ax.set_xlabel("energy E")
    ax.set_ylabel("regular fraction of the section area\n(points with SALI ≥ 10⁻⁸)")
    ax.set_title(f"{FRAC_N}×{FRAC_N} launch grid on the section x = 0, p_x > 0;\n"
                 "orbit called chaotic if SALI drops below 10⁻⁸ before time T", fontsize=9.5)
    ax.legend(loc="lower left", fontsize=8.5, framealpha=0.95)
    fig.suptitle("How much of Hénon–Heiles phase space is regular, as a function of energy?",
                 fontsize=11.5, y=1.04)
    fig.savefig(FIG / "regular_fraction_hh.png", dpi=130, bbox_inches="tight")
    plt.close(fig)


def periodic_orbit_shapes(energies=(1 / 12, 1 / 8)):
    scan = load_scan()
    ps.use()
    fig, axes = plt.subplots(1, len(energies), figsize=(6.4 * len(energies), 9.0))
    xs = np.linspace(-1, 1, 400)
    X, Yg = np.meshgrid(xs, xs)
    for ax, E in zip(np.atleast_1d(axes), energies):
        Ek = min(MAP_E, key=lambda e: abs(e - E))
        ax.contour(X, Yg, phi_hh(X, Yg), levels=[E], colors=["0.35"], linewidths=1.2)
        ax.contour(X, Yg, phi_hh(X, Yg), levels=[1 / 6], colors=["0.75"], linewidths=1.0)
        ax.axvline(0, color="0.6", lw=0.8, ls=":")
        seen = set()
        for po in scan[Ek]:
            k = family_of(po)
            w = orbit_points(po)
            name = FAMILY_NAME.get(k, "other")
            stab = "stable" if po.stable else "unstable"
            lab = (f"{name}: {stab}, T = {po.T:.3f}, R = {po.residue:+.3f}"
                   if k not in seen else None)
            seen.add(k)
            ax.plot(w[0], w[1], "-", color=FAMILY_COLOR.get(k, "k"), lw=1.8, label=lab)
            ax.plot(0.0, po.z[0], "o" if po.stable else "x", color=FAMILY_COLOR.get(k, "k"),
                    ms=7, mfc="none" if po.stable else None, mew=1.8)
        if 2 in seen:
            # third member of the stable triple: the straight line along the y-axis, between
            # the turning points phi(0, y) = E. It lies in the plane x = 0, so the section
            # search cannot find it; drawn here from the symmetry.
            yy = np.linspace(-0.7, 0.9, 4000)
            ok = yy[phi_hh(0.0, yy) < E]
            ax.plot([0, 0], [ok.min(), ok.max()], color=FAMILY_COLOR[2], lw=2.2, ls=(0, (1, 1.5)),
                    label="stable triple, 3rd member along the y-axis\n(lies in the section plane; "
                          "drawn by symmetry)")
        ax.plot([], [], color="0.35", label="zero-velocity curve Φ(x, y) = E")
        ax.plot([], [], color="0.75", label="escape contour Φ = 1/6 (through the 3 saddles)")
        ax.plot([], [], ls="none", marker="o", mfc="none", mec="k", label="section crossing (x = 0, "
                "p_x > 0): stable")
        ax.plot([], [], ls="none", marker="x", color="k", label="section crossing: unstable")
        ax.set_aspect("equal"); ax.set_xlim(-0.65, 0.65); ax.set_ylim(-0.95, 0.8)
        ax.set_xlabel("x"); ax.set_ylabel("y")
        ax.set_title(f"E = {MAP_E_NAME[Ek]} = {E:.4f}: the {len(scan[Ek])} period-1 section points\n"
                     "found by scan_periodic, integrated over one period")
        ax.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.08), framealpha=0.95)
    ax0, ax1 = np.atleast_1d(axes)[:2]
    ax0.text(0.02, 0.015,
             "Loop orbit: drawn twice (clockwise and anticlockwise copies overlap);\n"
             "they cross x = 0 with p_x > 0 at the top and bottom respectively.\n"
             "Triples: 3 copies related by the 120° rotation symmetry of HH.",
             transform=ax0.transAxes, fontsize=7.8, va="bottom",
             bbox=dict(fc="white", ec="0.7", alpha=0.95))
    ax1.text(0.02, 0.015,
             "At E = 1/8 the coarse seed grid finds only one loop crossing; the\n"
             "triple orbits still exist (found by continuation, see\n"
             "periodic_families_hh.png).",
             transform=ax1.transAxes, fontsize=7.8, va="bottom",
             bbox=dict(fc="white", ec="0.7", alpha=0.95))
    fig.suptitle("What do the Hénon–Heiles period-1 orbits (island centres and X-points) look like "
                 "in the (x, y) plane?", fontsize=12)
    fig.savefig(FIG / "periodic_orbits_hh.png", dpi=130, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    which = [a for a in sys.argv[1:] if not a.startswith("--")] or ["maps", "fraction", "orbits"]
    if "orbits" in which:
        periodic_orbit_shapes()
    if "maps" in which:
        chaos_maps()
    if "fraction" in which:
        regular_fraction()

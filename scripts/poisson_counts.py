"""Item 4 (classical): do section points of a chaotic orbit fill the chaotic
sea like a Poisson process?

Null hypothesis. The section map preserves area in (y, p_y), so an ergodic,
well-mixing chaotic orbit has a uniform invariant density on its component
and the number of crossings in a cell is (asymptotically) Poisson with mean
N * area(cell) / area(sea).

Three tests, all restricted to *interior* cells (every pixel in the main
chaotic component, so no partial-island area correction is needed):

 1. Global dispersion D = chi^2 / dof of interior-cell counts of the pooled
    orbits, vs thinning m (keep every m-th crossing of each orbit). Successive
    crossings are correlated, so D(m=1) > 1 even for a mixing orbit; D(m)
    should fall to 1 once m exceeds the correlation time. Sticky orbits have
    power-law correlations, so D(m) stays > 1.
 2. Count histogram of equal-area interior cells vs the Poisson pmf.
 3. Local dispersion across the M independent orbits: for each cell,
    D_c = var_k(n_ck) / mean_k(n_ck). Maps where the sea is not Poisson;
    plotted vs distance to the nearest island.

Structure: analyse(E) computes everything for one energy from saved data
(seconds); plot_maps() and plot_summary() only draw.

Writes figures/poisson_maps.png, figures/poisson_summary.png,
results/poisson_summary.txt
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Patch
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh.sea import load, SeaGeometry, block_counts, block_sum  # noqa: E402
from todahh import plotstyle as ps  # noqa: E402

ENERGIES = [0.105, 0.115, 0.125, 0.135, 0.145, 0.155, 0.163]
B = 4                      # cell = B x B map pixels
THIN = [1, 2, 4, 8, 16, 32, 64]
B_LOCAL, M_LOCAL = 6, 4  # local test: 6x6-pixel cells, every 4th crossing


def interior_cells(geo, b):
    """Boolean block grid: True where all b*b pixels are in the main sea."""
    full = block_sum(geo.comp.astype(float), b)
    return full == b * b


def global_dispersion(geo, d, b, m):
    """chi^2/dof of pooled interior-cell counts after thinning by m."""
    keep = np.zeros(len(d["t"]), bool)
    for k in np.unique(d["i"]):
        idx = np.nonzero(d["i"] == k)[0]
        keep[idx[::m]] = True
    i, j = geo.pixel(d["y"][keep], d["py"][keep])
    H = block_counts(i, j, geo.shape, b)
    cells = interior_cells(geo, b)
    n = H[cells]
    if len(n) < 5:
        return np.nan, n
    mu = n.mean()  # equal-area cells => equal expectation
    D = ((n - mu) ** 2).sum() / mu / (len(n) - 1)
    return D, n


def local_dispersion(geo, d, b, m):
    """Per-cell dispersion of counts across the independent orbits."""
    ks = np.unique(d["i"])
    Hs = []
    for k in ks:
        sel = d["i"] == k
        idx = np.nonzero(sel)[0][::m]
        i, j = geo.pixel(d["y"][idx], d["py"][idx])
        Hs.append(block_counts(i, j, geo.shape, b))
    Hs = np.array(Hs)
    mean = Hs.mean(0)
    var = Hs.var(0, ddof=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        Dc = np.where(mean > 5, var / mean, np.nan)
    return Dc, mean


def analyse(E):
    """All Poisson-count numbers for one energy (reads saved data only, seconds)."""
    d, cm = load(E)
    geo = SeaGeometry(cm, d["component"])

    # 1. global dispersion vs thinning
    Ds = [global_dispersion(geo, d, B, m)[0] for m in THIN]
    # 2. counts at m = 16 for the histogram panel
    D16, n16 = global_dispersion(geo, d, B, 16)

    # 3. local dispersion map & vs distance to islands. var/mean across
    # orbits does not depend on cell area, so edge cells (partly island)
    # are valid here — they are the ones that matter.
    cells = interior_cells(geo, B)
    Dc, mean = local_dispersion(geo, d, B_LOCAL, M_LOCAL)
    sea_px = block_sum(geo.comp.astype(float), B_LOCAL)
    with np.errstate(invalid="ignore", divide="ignore"):
        dist_blk = block_sum(geo.dist * geo.comp, B_LOCAL) / sea_px  # mean over sea pixels
    ok = np.isfinite(Dc) & (sea_px > 0)
    prof = None
    if ok.sum() > 10:
        bins = np.arange(0, np.nanmax(dist_blk[ok]) + 2, 2)
        which = np.digitize(dist_blk[ok], bins)
        med = [np.median(Dc[ok][which == w]) if (which == w).sum() > 3 else np.nan
               for w in range(1, len(bins))]
        prof = ((bins[:-1] + 1) * geo.dy, np.array(med))
    near = ok & (dist_blk <= 3); far = ok & (dist_blk > 6)
    D_near = np.nanmedian(Dc[near]) if near.any() else np.nan
    D_far = np.nanmedian(Dc[far]) if far.any() else np.nan
    row = (E, *Ds, D_near, D_far, cells.sum())
    print(f"E={E}: D(m)={np.round(Ds, 2)}  local D near islands={D_near:.2f} "
          f"(n={near.sum()}) far={D_far:.2f} (n={far.sum()})  interior cells={cells.sum()}",
          flush=True)
    return dict(E=E, row=row, Ds=Ds, D16=D16, n16=n16, Dc=Dc, prof=prof, geo=geo)


def plot_maps(res):
    """figures/poisson_maps.png: local dispersion D_c over the section, one panel per E."""
    ps.use()
    fig, axs = plt.subplots(2, 4, figsize=(17, 9), layout="constrained")
    axs = axs.ravel()
    cmap = plt.get_cmap("RdYlBu_r").with_extremes(bad="0.88")
    # colour = log10 D_c, diverging about log10 D_c = 0 (Poisson), range D_c = 0.32 ... 32
    norm = TwoSlopeNorm(vmin=-0.5, vcenter=0.0, vmax=1.5)
    for a, r in zip(axs, res):
        geo = r["geo"]
        ext = [geo.Y.min(), geo.Y.max(), geo.PY.min(), geo.PY.max()]
        with np.errstate(invalid="ignore", divide="ignore"):
            logD = np.log10(r["Dc"])
        im = a.imshow(np.ma.masked_invalid(logD), origin="lower", extent=ext, norm=norm,
                      cmap=cmap, aspect="auto", interpolation="nearest")
        # pixel-level overlays: forbidden region white, islands dark grey
        a.contourf(geo.Y, geo.PY, (~geo.mask).astype(float), levels=[0.5, 1.5], colors=["white"])
        a.contourf(geo.Y, geo.PY, geo.obstacle.astype(float), levels=[0.5, 1.5], colors=["0.45"])
        a.contour(geo.Y, geo.PY, geo.mask.astype(float), levels=[0.5], colors="k", linewidths=0.6)
        Dn, Df = r["row"][-3], r["row"][-2]
        a.set_title(f"E = {r['E']}:  median D_c  near islands {Dn:.1f},  far {Df:.1f}"
                    if np.isfinite(Df) else f"E = {r['E']}:  median D_c near islands {Dn:.1f}\n"
                    "(thin sea: no cell far from islands)")
        a.set_xlabel(ps.SECTION_Y)
        a.set_ylabel(ps.SECTION_PY)
        a.grid(False)
    leg = axs[-1]
    leg.axis("off")
    leg.legend(handles=[Patch(color="0.45", label="regular islands (outside the main sea)"),
                        Patch(color="0.88", label="sea, but too few counts for an estimate\n"
                                                  "(< 5 crossings per orbit per cell on average)"),
                        Patch(facecolor="white", edgecolor="k", label="energetically forbidden")],
               loc="upper left", fontsize=9, frameon=False)
    leg.text(0.0, 0.66,
             "Each cell: 6 × 6 map pixels. For each of the\n16 independent orbits (every 4th crossing)"
             "\ncount its crossings n_k in the cell, then\n"
             "D_c = var_k(n_k) / mean_k(n_k).\n"
             "Poisson (independent, uniform filling): D_c = 1.\n"
             "D_c > 1: orbits disagree more than chance\n(some get stuck there, others rarely come).\n"
             "'near' = within 3 pixels of an island, 'far' > 6.",
             fontsize=9, transform=leg.transAxes, va="top")
    cax = leg.inset_axes([0.05, 0.1, 0.85, 0.06])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal", extend="both")
    cb.ax.set_xscale("linear")  # bar linear in log10 D_c (TwoSlopeNorm would stretch one side)
    cb.set_ticks(np.log10([0.5, 1, 2, 5, 10, 30]))
    cb.set_ticklabels(["0.5", "1", "2", "5", "10", "30"])
    cb.set_label("local dispersion index D_c = var/mean (log scale)\npale yellow: D_c = 1 (Poisson);  "
                 "red: over-dispersed;  blue: under-dispersed")
    fig.suptitle("Where is the chaotic sea not Poisson?  Local dispersion of section counts across "
                 "16 independent chaotic orbits", fontsize=12)
    fig.savefig(ROOT / "figures" / "poisson_maps.png", dpi=120, bbox_inches="tight")
    plt.close(fig)


def plot_summary(res):
    """figures/poisson_summary.png: D(m), count histogram, D_c vs distance to islands."""
    ps.use()
    fig, ax = plt.subplots(1, 3, figsize=(17, 5.6), layout="constrained")
    marks = "osv^DPX"
    for c, r in enumerate(res):
        mk = marks[c % len(marks)]
        ax[0].loglog(THIN, r["Ds"], "-", marker=mk, color=ps.energy_color(r["E"]), label=f"E = {r['E']}")
        if r["prof"] is not None:
            ax[2].semilogy(*r["prof"], "-", marker=mk, color=ps.energy_color(r["E"]), ms=4,
                           label=f"E = {r['E']}")
    a = ax[0]
    a.axhline(1, color="k", lw=0.9)
    a.text(1.05, 0.93, "D = 1: Poisson", fontsize=8.5, va="top")
    a.annotate("E = 0.105: only 17 interior\ncells (thin sea), unreliable", (64, 0.553),
               xytext=(4, 0.62), fontsize=8, arrowprops=dict(arrowstyle="->", lw=0.6))
    a.set_xticks(THIN)
    a.set_xticklabels([str(m) for m in THIN])
    a.set_xlabel("thinning m  (keep every m-th section crossing of each orbit)")
    a.set_ylabel("global dispersion index D = χ²/dof\n(≈ var/mean of counts in equal cells)")
    a.set_title("(a) All 16 orbits pooled, cells fully inside the sea:\n"
                "does D fall to 1 once successive crossings are decorrelated?")
    a.legend(fontsize=7.5, loc="upper right")

    # 2. histogram vs Poisson at m=16, the first energy >= 0.125
    r = next(r for r in res if r["E"] >= 0.125)
    n, D16 = r["n16"], r["D16"]
    mu = n.mean()
    k = np.arange(int(n.max()) + 2)
    a = ax[1]
    a.hist(n, bins=np.arange(-0.5, n.max() + 1.5), density=True, color="0.65",
           label=f"measured: {len(n)} interior cells ({B} × {B} pixels)")
    a.plot(k, stats.poisson.pmf(k, mu), "r-", lw=1.5,
           label=f"Poisson with the same mean ({mu:.1f})")
    a.set_xlabel("n  (crossings per cell, every 16th crossing kept)")
    a.set_ylabel("fraction of cells")
    a.set_title(f"(b) Count distribution at E = {r['E']}, m = 16:\n"
                f"close to Poisson, slightly wider (D = {D16:.2f})")
    a.legend(fontsize=8, loc="upper left")

    a = ax[2]
    a.axhline(1, color="k", lw=0.9)
    a.text(0.37, 0.93, "D_c = 1: Poisson", fontsize=8.5, va="top", ha="right")
    a.set_xlabel("distance from the cell to the nearest island  (in units of y)")
    a.set_ylabel("median local dispersion index D_c\n(var/mean across the 16 orbits)")
    a.set_title("(c) Is the non-Poisson behaviour concentrated at island edges?\n"
                "(6 × 6-pixel cells, every 4th crossing; median in 2-pixel distance bins)")
    a.legend(fontsize=7.5, loc="upper right")
    ps.energy_colorbar(fig, ax[2], label="energy E (line colour in (a), (c))")
    fig.suptitle("Do the section crossings of a chaotic orbit fill the sea like a Poisson process "
                 "(uniform and independent)?", fontsize=12)
    fig.savefig(ROOT / "figures" / "poisson_summary.png", dpi=130, bbox_inches="tight")
    plt.close(fig)


def main():
    res = []
    for E in ENERGIES:
        try:
            res.append(analyse(E))
        except FileNotFoundError:
            print(f"E={E}: data missing, skipped")
    np.savetxt(ROOT / "results" / "poisson_summary.txt", np.array([r["row"] for r in res]),
               header="E " + " ".join(f"D_m{m}" for m in THIN)
                      + " local_D_near_islands local_D_far n_interior_cells",
               fmt="%.4g")
    plot_maps(res)
    plot_summary(res)


if __name__ == "__main__":
    main()

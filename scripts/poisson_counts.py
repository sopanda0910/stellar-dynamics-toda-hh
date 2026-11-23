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

Writes figures/poisson_maps.png, figures/poisson_summary.png,
results/poisson_summary.txt
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh.sea import load, SeaGeometry, block_counts, block_sum  # noqa: E402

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


def main():
    rows = []
    fig_m, ax_m = plt.subplots(1, len(ENERGIES), figsize=(3.3 * len(ENERGIES), 3.6))
    fig_s, ax_s = plt.subplots(1, 3, figsize=(15, 4.3))
    cmap_e = plt.cm.viridis(np.linspace(0, 0.9, len(ENERGIES)))
    hist_done = False
    for c, (ax, E) in enumerate(zip(ax_m, ENERGIES)):
        try:
            d, cm = load(E)
        except FileNotFoundError:
            print(f"E={E}: data missing, skipped")
            continue
        geo = SeaGeometry(cm, d["component"])

        # 1. global dispersion vs thinning
        Ds = [global_dispersion(geo, d, B, m)[0] for m in THIN]
        ax_s[0].loglog(THIN, Ds, "o-", color=cmap_e[c], label=f"E={E}")

        # 2. histogram vs Poisson at large thinning, one mid energy
        if not hist_done and E >= 0.125:
            D64, n = global_dispersion(geo, d, B, 16)
            mu = n.mean()
            k = np.arange(int(n.max()) + 2)
            ax_s[1].hist(n, bins=np.arange(-0.5, n.max() + 1.5), density=True,
                         color="0.7", label=f"interior cells (E={E}, m=16)")
            ax_s[1].plot(k, stats.poisson.pmf(k, mu), "r-", label=f"Poisson, mean {mu:.1f}")
            ax_s[1].set_xlabel("crossings per cell"); ax_s[1].legend(fontsize=8)
            ax_s[1].set_title(f"count histogram, D = {D64:.2f}")
            hist_done = True

        # 3. local dispersion map & vs distance to islands. var/mean across
        # orbits does not depend on cell area, so edge cells (partly island)
        # are valid here — they are the ones that matter.
        cells = interior_cells(geo, B)
        Dc, mean = local_dispersion(geo, d, B_LOCAL, M_LOCAL)
        sea_px = block_sum(geo.comp.astype(float), B_LOCAL)
        with np.errstate(invalid="ignore", divide="ignore"):
            dist_blk = block_sum(geo.dist * geo.comp, B_LOCAL) / sea_px  # mean over sea pixels
        im = ax.imshow(np.log10(Dc), origin="lower",
                       extent=[geo.Y.min(), geo.Y.max(), geo.PY.min(), geo.PY.max()],
                       vmin=-0.5, vmax=1.5, cmap="RdBu_r", aspect="auto")
        ax.contourf(geo.Y, geo.PY, geo.obstacle.astype(float), levels=[0.5, 1.5],
                    colors=["0.75"])
        ax.set_title(f"E={E}"); ax.set_xlabel("y")
        ok = np.isfinite(Dc) & (sea_px > 0)
        if ok.sum() > 10:
            bins = np.arange(0, np.nanmax(dist_blk[ok]) + 2, 2)
            which = np.digitize(dist_blk[ok], bins)
            med = [np.median(Dc[ok][which == w]) if (which == w).sum() > 3 else np.nan
                   for w in range(1, len(bins))]
            dy = geo.dy
            ax_s[2].semilogy((bins[:-1] + 1) * dy, med, "o-", color=cmap_e[c], label=f"E={E}")
        near = ok & (dist_blk <= 3); far = ok & (dist_blk > 6)
        D_near = np.nanmedian(Dc[near]) if near.any() else np.nan
        D_far = np.nanmedian(Dc[far]) if far.any() else np.nan
        rows.append((E, *Ds, D_near, D_far, cells.sum()))
        print(f"E={E}: D(m)={np.round(Ds, 2)}  local D near islands={D_near:.2f} "
              f"(n={near.sum()}) far={D_far:.2f} (n={far.sum()})  interior cells={cells.sum()}",
              flush=True)

    ax_m[0].set_ylabel("p_y")
    fig_m.colorbar(im, ax=ax_m, label="log10 local dispersion D_c (0 = Poisson)", shrink=0.8)
    fig_m.suptitle("Where is the chaotic sea not Poisson?  D_c = var/mean of counts across 16 "
                   f"independent orbits (thinned ×{M_LOCAL}, {B_LOCAL}×{B_LOCAL}-pixel cells); "
                   "grey = islands")
    fig_m.savefig(ROOT / "figures" / "poisson_maps.png", dpi=120, bbox_inches="tight")

    ax_s[0].axhline(1, color="k", lw=0.8)
    ax_s[0].set_xlabel("thinning m (keep every m-th crossing)")
    ax_s[0].set_ylabel("global dispersion D = χ²/dof")
    ax_s[0].set_title("pooled interior cells"); ax_s[0].legend(fontsize=7)
    ax_s[2].axhline(1, color="k", lw=0.8)
    ax_s[2].set_xlabel("distance to nearest island (in y units)")
    ax_s[2].set_ylabel("median local dispersion D_c")
    ax_s[2].set_title("non-Poisson near islands?"); ax_s[2].legend(fontsize=7)
    fig_s.tight_layout()
    fig_s.savefig(ROOT / "figures" / "poisson_summary.png", dpi=130)
    np.savetxt(ROOT / "results" / "poisson_summary.txt", np.array(rows),
               header="E " + " ".join(f"D_m{m}" for m in THIN) + " local_D_near_islands local_D_far n_interior_cells",
               fmt="%.4g")


if __name__ == "__main__":
    main()

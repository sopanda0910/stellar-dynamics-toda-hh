"""Shared plotting conventions for every figure in the project.

    from todahh import plotstyle as ps
    ps.use()                                  # rcParams (fonts, grid, sizes)
    c = ps.energy_color(E)                    # one colour per energy, same in every figure
    ps.energy_colorbar(fig, ax, energies)     # colourbar explaining those colours
    im = ps.sali_image(ax, cm)                # log10 SALI section map, fixed colour scale
    ps.sali_colorbar(fig, im, ax)             # its colourbar, with the chaos threshold marked

Labels used throughout (keep figures consistent):
    SECTION_Y  = "y  (on the section x = 0, p_x > 0)"
    SECTION_PY = "p_y"
"""
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

E_MIN, E_MAX = 0.0, 1 / 6          # HH escape energy; colours span the bound range
ENERGY_CMAP = "viridis"
SALI_CMAP = "magma"
SALI_RANGE = (-12, 0)
SALI_THRESHOLD = -8                 # log10 SALI below this => chaotic (todahh.fastint.SALI_CHAOS)

SECTION_Y = "y  (section x = 0, p_x > 0)"
SECTION_PY = "p_y"


def use():
    mpl.rcParams.update({
        "font.size": 10, "axes.titlesize": 10.5, "axes.labelsize": 10,
        "legend.fontsize": 8.5, "xtick.labelsize": 9, "ytick.labelsize": 9,
        "axes.grid": True, "grid.alpha": 0.25, "figure.dpi": 100, "savefig.dpi": 130,
        "savefig.bbox": "tight",
    })


def _norm(lo=E_MIN, hi=E_MAX):
    return mpl.colors.Normalize(lo, hi)


def energy_color(E, lo=0.02, hi=E_MAX):
    """Colour for energy E (same mapping in every figure; lo/hi clip the range)."""
    return plt.get_cmap(ENERGY_CMAP)(0.08 + 0.84 * (E - lo) / (hi - lo))


def energy_colorbar(fig, ax, lo=0.02, hi=E_MAX, label="energy E"):
    cmap = mpl.colors.LinearSegmentedColormap.from_list(
        "e", [plt.get_cmap(ENERGY_CMAP)(t) for t in np.linspace(0.08, 0.92, 64)])
    sm = mpl.cm.ScalarMappable(norm=_norm(lo, hi), cmap=cmap)
    return fig.colorbar(sm, ax=ax, label=label)


def sali_image(ax, cm, **kw):
    """Show a cached chaos map (todahh.grid.chaos_map) as log10 SALI in (y, p_y)."""
    ls = np.where(cm["mask"], cm["log_sali"], np.nan)
    im = ax.imshow(ls, origin="lower", cmap=SALI_CMAP, vmin=SALI_RANGE[0], vmax=SALI_RANGE[1],
                   aspect="auto", interpolation="nearest",
                   extent=[cm["Y"].min(), cm["Y"].max(), cm["PY"].min(), cm["PY"].max()], **kw)
    return im


def sali_colorbar(fig, im, ax, **kw):
    cb = fig.colorbar(im, ax=ax, **kw)
    cb.set_label("log₁₀ SALI   (< −8: chaotic; ≈ 0: regular)")
    cb.ax.axhline(SALI_THRESHOLD, color="c", lw=1.5)
    return cb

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
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

# ------------------------------------------------------------------ where each figure lives
# figures/<folder>/<name>.png, folders in the order of the project's line of reasoning (README section 2).
# Every script saves through figpath(name), so this table is the only place a figure's location is set.
# Scripts that take --k7 write "<name>_k7.png"; that version is the canonical one and is filed under the plain
# name. Their k1 <= 3 versions are kept in figures/archive_k1le3/ for comparison only.
FIG_ROOT = Path(__file__).resolve().parents[1] / "figures"
FOLDERS = {
    "01_hh_phase_space": ["chaos_maps_hh", "regular_fraction_hh", "periodic_orbits_hh", "periodic_families_hh",
                          "sos_compare", "sos_gallery", "note_potential_contours", "chain_orbits"],
    "02_toda_tori": ["toda_actions", "note_actions_stepping", "note_check1_spectrum", "note_check2_angles"],
    "03_first_order_toda": ["resonances_kOmega", "islands_compare", "islands_phase", "phase3_summary"],
    "04_toda_vs_oscillator": ["compare_integrals_fraction", "compare_integrals_maps", "compare_integrals_sections",
                              "stability_compare", "loop_chains"],
    "05_origin_of_chaos": ["toda_to_hh_maps", "toda_to_hh_scaling", "toda_to_hh_order", "quartic_comparison",
                           "harmonic_channels", "harmonic_channels_maps", "twist_test", "second_order"],
    "06_structural_member": ["reference_comparison", "chirikov_overlap", "chirikov_dense", "chaotic_fraction",
                             "second_order_full"],
    "07_resonant_reference_and_layer": ["resonant_reference", "separatrix_three_ways", "overlap_chaos_map", "resonance_staircase", "chaotic_layer", "second_order_layer",
                                        "second_order_layer_cal"],
    "08_stickiness": ["stickiness", "sticky_zones", "sticky_attribution", "poisson_summary", "poisson_maps",
                      "orbit_gallery"],
    "09_method_checks": ["method_checks"],
    "10_torus_mapping": ["torus_mapping"],
    "11_resonance_overlap": ["overlap_story"],
}
K7_CAPABLE = {"chirikov_overlap", "chirikov_dense", "chaotic_fraction", "second_order_full", "resonant_reference",
              "chaotic_layer", "second_order_layer", "second_order_layer_cal"}
ARCHIVE_K3 = "archive_k1le3"


def _folder_of(stem):
    """Folder of the longest registered name that is stem itself or a prefix "<name>_..." of it
    (orbit_gallery_E0.125 -> orbit_gallery; second_order_layer_cal is its own entry, not second_order)."""
    hits = [(len(n), folder) for folder, names in FOLDERS.items() for n in names
            if stem == n or stem.startswith(n + "_")]
    if not hits:
        raise KeyError(f"figure '{stem}' has no folder: add it to todahh.plotstyle.FOLDERS")
    return max(hits)[1]


def figpath(name):
    """Path to save figure `name` (e.g. "chaotic_layer_k7.png"); creates the folder.
    "<x>_k7" -> <folder>/<x>.png (canonical); a K7_CAPABLE figure without _k7 -> archive_k1le3/<x>.png."""
    p = Path(name)
    stem, ext = p.stem, p.suffix or ".png"
    k7 = "_k7" in stem
    base = stem.replace("_k7", "")
    root = base.split("__")[0]              # "<name>__<part>" = one of several panels split from <name>
    if base in K7_CAPABLE or root in K7_CAPABLE:
        folder = _folder_of(root) if k7 else ARCHIVE_K3
    else:
        folder = _folder_of(root)
    out = FIG_ROOT / folder / (base + ext)
    out.parent.mkdir(parents=True, exist_ok=True)
    return out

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

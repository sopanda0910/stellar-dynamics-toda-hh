"""Head-to-head, part 1: approximate integrals.

Question: does perturbation theory about Toda describe HH better than the
standard perturbation theory about the harmonic oscillator?  Each theory
supplies an approximate second integral F(z) of HH; we test how well each is
conserved along true HH orbits.

Integrals compared
  * oscillator: Gustavson's (1966) Birkhoff normal-form integral G_N, kept to
    total degree N = 4, 6, 8, 10 (todahh/gustavson.py)
  * Toda, zeroth order: the Toda fast action J1(H_T(z), I(z))  (H_T = Toda
    energy of the HH point z, I = Henon's Toda integral)
  * Toda, first order: J1' = J1 + sum_{k != 0} k1 h_k / (k.Omega)
    (scripts/toda_first_order.py; tabulated on a node grid over each section by
    scripts/toda_section_nodes.py and interpolated here)
  * Henon's raw I, for reference (also a zeroth-order Toda integral).

Score.  HH orbits launched on an N_GRID x N_GRID grid of the x=0 section are
integrated for T_RUN; F is evaluated at every section crossing.  For each orbit
    spread = std of F along the orbit / (0.5-99.5% range of the per-orbit means
             of F over all regular orbits)
i.e. "how much F wobbles on one orbit" relative to "how much F differs between
tori".  (Normalising by the range of *all* values of F would reward a badly
conserved F, whose own wobble inflates that range.)  An orbit is 'captured' at
tolerance tol if spread < tol.  Only HH's *regular* orbits (SALI from the
cached chaos maps) are scored: no integral can capture a chaotic orbit.

Usage
  python scripts/compare_integrals.py           # compute (~5 min, 1 core) + plot
  python scripts/compare_integrals.py --plot    # re-plot from saved results (~1 min)

Writes results/compare_integrals.txt, results/compare_integrals_data.npz,
figures/compare_integrals_fraction.png, figures/compare_integrals_maps.png,
figures/compare_integrals_sections.png
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from scipy.interpolate import CloughTocher2DInterpolator

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh import fastint  # noqa: E402
from todahh import plotstyle as ps  # noqa: E402
from todahh.grid import section_grid, chaos_map_cached  # noqa: E402
from todahh.potentials import phi_hh, henon_integral  # noqa: E402
from todahh.gustavson import gustavson_integral, PolyEval  # noqa: E402

ENERGIES = [1 / 12, 0.105, 0.125, 0.145, 0.163]
N_GRID, T_RUN = 70, 600.0
TOLS = [0.03, 0.01, 0.003]
GUST_ORDERS = [4, 6, 8, 10]
SECTION_E = [1 / 12, 0.125]          # energies shown in compare_integrals_sections.png
SECTION_EVERY = 37                   # plot every 37th orbit's crossings there
DATA = ROOT / "results" / "compare_integrals_data.npz"
TXT = ROOT / "results" / "compare_integrals.txt"

NAMES = [f"Gustavson order {N}" for N in GUST_ORDERS] + \
        ["Toda, 0th order: J1", "Toda, 1st order: J1'", "Hénon's I (raw)",
         "structural Toda member, 1st order: J1'"]


# ------------------------------------------------------------- integrals
class TodaNodes:
    """Toda fast action on the HH section at energy E, zeroth order (J1) or
    first order (J1' = J1 + sum k1 h_k/(k.Omega)), from exact tori on the node
    grid of scripts/toda_section_nodes.py, C1 (Clough-Tocher) interpolation
    in (y, p_y). Interpolation error is measured on random off-node tori."""

    def __init__(self, E, order, tag="toda_nodes"):
        d = np.load(ROOT / "results" / f"{tag}_E{E:.5f}.npz")
        v = d["v"]
        f = v[:, 0] + (v[:, 2] if order == 1 else 0)
        ok = np.isfinite(f)
        self.f = CloughTocher2DInterpolator(np.column_stack([d["y"][ok], d["py"][ok]]), f[ok])
        tv = d["tv"]
        tf = tv[:, 0] + (tv[:, 2] if order == 1 else 0)
        tok = np.isfinite(tf)
        err = np.abs(self.f(d["ty"][tok], d["tpy"][tok]) - tf[tok])
        rng = np.nanquantile(f[ok], 0.995) - np.nanquantile(f[ok], 0.005)
        self.interp_err = np.nanmedian(err) / rng, np.nanquantile(err, 0.9) / rng

    def __call__(self, w):
        return self.f(w[..., 1], w[..., 3])


def methods(E):
    m = {f"Gustavson order {N}": PolyEval(gustavson_integral(N)) for N in GUST_ORDERS}
    m["Toda, 0th order: J1"] = TodaNodes(E, 0)
    m["Toda, 1st order: J1'"] = TodaNodes(E, 1)
    if (ROOT / "results" / f"toda_nodes_struct_E{E:.5f}.npz").exists():
        m["structural Toda member, 1st order: J1'"] = TodaNodes(E, 1, tag="toda_nodes_struct")
    m["Hénon's I (raw)"] = henon_integral
    for k in [k for k in m if k.startswith(("Toda", "structural"))]:
        print(f"E={E:.4f} {k}: interpolation error / range: median {m[k].interp_err[0]:.1e}, "
              f"90% {m[k].interp_err[1]:.1e}", flush=True)
    return m


# ------------------------------------------------------------- runs
def crossings(E):
    Y, PY, mask, w0 = section_grid(E, "hh", N_GRID)
    r = fastint.run(w0, T_RUN, pot="hh", tangent=False, record_sos=True)
    k, t, y, py = r["sos"]
    px = np.sqrt(np.maximum(2 * (E - phi_hh(0.0, y)) - py * py, 0))
    W = np.column_stack([np.zeros_like(y), y, px, py])
    return Y, PY, mask, w0, k, W, r["escaped"]


def regular_lookup(E, w0):
    n = 100 if abs(E - 1 / 12) < 1e-6 else 120
    cm = chaos_map_cached(E, "hh", n=n, t_end=3000.0)
    yy, pp = cm["Y"][0], cm["PY"][:, 0]
    j = np.clip(np.rint((w0[:, 1] - yy[0]) / (yy[1] - yy[0])).astype(int), 0, len(yy) - 1)
    i = np.clip(np.rint((w0[:, 3] - pp[0]) / (pp[1] - pp[0])).astype(int), 0, len(pp) - 1)
    reg = ~cm["chaotic"][i, j].astype(bool) & cm["mask"][i, j].astype(bool)
    return reg


def spreads(F, k, n_orb, reg):
    """std of F along each orbit / spread of F *between* regular orbits
    (0.5-99.5% range of the per-orbit means). Normalising by the range of all
    values would reward an integral for being badly conserved (its own
    oscillation inflates the range)."""
    cnt = np.bincount(k, minlength=n_orb)
    s1 = np.bincount(k, F, minlength=n_orb)
    s2 = np.bincount(k, F * F, minlength=n_orb)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = s1 / cnt
        sd = np.sqrt(np.maximum(s2 / cnt - mean ** 2, 0))
    ok = reg & (cnt >= 20)
    rng = np.quantile(mean[ok], 0.995) - np.quantile(mean[ok], 0.005)
    return np.where(cnt >= 20, sd / rng, np.nan)


def compute():
    rows, save = [], {}
    for iE, E in enumerate(ENERGIES):
        M = methods(E)
        Y, PY, mask, w0, k, W, esc = crossings(E)
        reg = regular_lookup(E, w0) & ~esc
        save.update({f"E{iE}_Y": Y, f"E{iE}_PY": PY, f"E{iE}_mask": mask, f"E{iE}_reg": reg})
        if any(abs(E - e) < 1e-9 for e in SECTION_E):
            sel = np.isin(k, np.arange(0, len(w0), SECTION_EVERY))
            save[f"E{iE}_sos"] = W[sel][:, [1, 3]]
        for iM, name in enumerate(NAMES):
            Fv = M[name](W)
            good = np.isfinite(Fv)
            s = spreads(Fv[good], k[good], len(w0), reg)
            save[f"E{iE}_M{iM}"] = s
            fr = [np.nanmean(s[reg] < tol) for tol in TOLS]
            rows.append((E, name, reg.mean(), *fr, np.nanmedian(s[reg])))
            print(f"E={E:.4f} {name:30s} regular={reg.mean():.3f} captured(<{TOLS[1]})={fr[1]:.3f} "
                  f"median spread={np.nanmedian(s[reg]):.2e}", flush=True)
    with open(TXT, "w", encoding="utf8") as f:
        f.write("# E | method | regular_fraction | captured(<0.03) captured(<0.01) captured(<0.003) "
                "| median normalised spread on regular orbits\n")
        for r in rows:
            f.write(f"{r[0]:.5f} | {r[1]} | {r[2]:.4f} | {r[3]:.4f} {r[4]:.4f} {r[5]:.4f} | {r[6]:.3e}\n")
    np.savez_compressed(DATA, energies=np.array(ENERGIES), names=np.array(NAMES), **save)


# ------------------------------------------------------------- plotting
LABEL = {f"Gustavson order {N}": f"oscillator normal form, order N={N}" for N in GUST_ORDERS}
LABEL.update({"Toda, 0th order: J1": "Toda zeroth order J₁",
              "Toda, 1st order: J1'": "Toda first order J₁′",
              "Hénon's I (raw)": "Hénon's Toda integral I (raw)",
              "structural Toda member, 1st order: J1'": "structural Toda member, first order J₁′"})
SHORT = {f"Gustavson order {N}": f"oscillator N={N}" for N in GUST_ORDERS}
SHORT.update({"Toda, 0th order: J1": "Toda 0th order J₁", "Toda, 1st order: J1'": "Toda 1st order J₁′",
              "Hénon's I (raw)": "Hénon's I",
              "structural Toda member, 1st order: J1'": "structural Toda J₁′"})


def style(nm):
    """Oscillator orders: blue ramp, darker = higher N, dashed.  Toda: red,
    solid, first order thick.  Henon's I: grey dotted."""
    if nm.startswith("Gust"):
        N = int(nm.split()[-1])
        return dict(color=plt.cm.Blues(0.35 + 0.6 * (N - 4) / 6), ls="--", marker="o", lw=1.5)
    if nm.startswith("structural"):
        return dict(color="C2", ls="-", marker="*", lw=2.6)
    if "1st" in nm:
        return dict(color="#b2182b", ls="-", marker="^", lw=2.6)
    if "0th" in nm:
        return dict(color="#f4a582", ls="-", marker="v", lw=1.8)
    return dict(color="0.45", ls=":", marker="s", lw=1.5)


def read_rows():
    rows = []
    for line in open(TXT, encoding="utf8"):
        if line.startswith("#"):
            continue
        a = [s.strip() for s in line.split("|")]
        rows.append((float(a[0]), a[1], float(a[2]), *map(float, a[3].split()), float(a[4])))
    return rows


def plot_fraction(rows):
    fig, axs = plt.subplots(2, 2, figsize=(12, 9.2))
    ax = axs.ravel()
    for nm in NAMES:
        rr = [r for r in rows if r[1] == nm]
        E = [r[0] for r in rr]
        ax[0].plot(E, [r[6] for r in rr], ms=5, label=LABEL[nm], **style(nm))
        for c in range(3):
            ax[1 + c].plot(E, [r[3 + c] for r in rr], ms=5, **style(nm))
    a = ax[0]
    a.set_yscale("log")
    a.set(xlabel="energy E", ylabel="median spread of the integral along an orbit\n÷ spread between tori",
          title="(a) typical conservation error on regular orbits")
    a.text(0.98, 0.03, "lower = better conserved", transform=a.transAxes, fontsize=9, color="0.3", ha="right")
    for c, tol in enumerate(TOLS):
        a = ax[1 + c]
        a.set(xlabel="energy E", ylabel="fraction of regular HH orbits captured", ylim=(-0.03, 1.03),
              title=f"({'bcd'[c]}) fraction captured: spread < {tol}")
        a.text(0.02, 0.97, "higher = better", transform=a.transAxes, fontsize=9, color="0.3", va="top")
    # regular fraction of the section, for context
    reg = sorted({(r[0], r[2]) for r in rows})
    for c, a in enumerate(ax):
        if c == 0:
            continue
        a.set_xticks([r[0] for r in reg])
        a.set_xticklabels([f"{e:.3f}" for e, _ in reg], fontsize=8)
    ax[0].set_xticks([r[0] for r in reg])
    ax[0].set_xticklabels([f"{e:.3f}\n({f:.0%} reg.)" for e, f in reg], fontsize=8)
    fig.legend(*ax[0].get_legend_handles_labels(), loc="lower center", ncol=4, frameon=False,
               bbox_to_anchor=(0.5, -0.005))
    fig.suptitle("Which approximate integral of HH is best conserved: oscillator (Birkhoff–Gustavson) "
                 "normal form or Toda perturbation theory?\n"
                 "spread = std of the integral along one HH orbit (T = 600) ÷ range of its orbit-means "
                 "over all regular orbits; 'captured' = spread below the tolerance", fontsize=10.5)
    fig.tight_layout(rect=(0, 0.075, 1, 1))
    fig.savefig(ROOT / "figures" / "compare_integrals_fraction.png", dpi=125)
    plt.close(fig)


def plot_maps(D):
    show = NAMES[:-1]                   # drop Henon's raw I (it's in the fraction plot)
    nE, nM = len(ENERGIES), len(show)
    fig, ax = plt.subplots(nE, nM, figsize=(2.55 * nM + 1.6, 2.45 * nE + 1.2))
    cmap = plt.get_cmap("viridis_r").copy()
    cmap.set_bad("white")
    for r, E in enumerate(ENERGIES):
        Y, PY, mask, reg = (D[f"E{r}_{k}"] for k in ("Y", "PY", "mask", "reg"))
        chaos = np.zeros(Y.shape); chaos[mask] = ~reg
        for c, nm in enumerate(show):
            s = D[f"E{r}_M{NAMES.index(nm)}"]
            img = np.full(Y.shape, np.nan)
            with np.errstate(divide="ignore"):
                img[mask] = np.log10(s)
            a = ax[r, c]
            im = a.imshow(img, origin="lower", cmap=cmap, vmin=-4, vmax=0, aspect="auto",
                          interpolation="nearest", extent=[Y.min(), Y.max(), PY.min(), PY.max()])
            a.contour(Y, PY, chaos, levels=[0.5], colors="r", linewidths=0.6)
            a.grid(False)
            a.tick_params(labelsize=7)
            if r == 0:
                a.set_title(SHORT[nm], fontsize=9.5)
            if c == 0:
                a.set_ylabel(f"E = {E:.3f}\n\n" + ps.SECTION_PY, fontsize=9)
            else:
                a.set_yticklabels([])
            if r == nE - 1:
                a.set_xlabel("y (section x = 0)", fontsize=8.5)
    fig.subplots_adjust(left=0.07, right=0.86, bottom=0.07, top=0.91, wspace=0.08, hspace=0.18)
    cax = fig.add_axes([0.895, 0.3, 0.015, 0.45])
    cb = fig.colorbar(im, cax=cax, extend="both")
    cb.set_label("log₁₀ [ spread of the integral along this orbit ÷ spread between tori ]")
    cb.ax.text(0.5, -0.06, "better\nconserved", transform=cb.ax.transAxes, ha="center", va="top", fontsize=8)
    cb.ax.text(0.5, 1.06, "not\nconserved", transform=cb.ax.transAxes, ha="center", va="bottom", fontsize=8)
    fig.legend(handles=[Line2D([], [], color="r", lw=1.2, label="boundary of HH's chaotic region (SALI)"),
                        Line2D([], [], color="w", marker="s", mfc="white", mec="0.5", ms=8,
                               label="white: outside the energy surface")],
               loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.45, 0.0))
    fig.suptitle("Where on the HH surface of section is each approximate integral conserved?\n"
                 "each pixel = one HH orbit launched there; yellow = integral nearly constant along the "
                 "orbit, purple = varies as much as between tori", fontsize=11)
    fig.savefig(ROOT / "figures" / "compare_integrals_maps.png", dpi=110)
    plt.close(fig)


def plot_sections(D):
    shown = ["Gustavson order 8", "Toda, 1st order: J1'"]
    col = {"Gustavson order 8": plt.cm.Blues(0.85), "Toda, 1st order: J1'": "#b2182b"}
    fig, ax = plt.subplots(2, 3, figsize=(15, 9.6), sharey="row", sharex="row")
    for r, E in enumerate(SECTION_E):
        iE = [i for i, e in enumerate(ENERGIES) if abs(e - E) < 1e-9][0]
        Y, PY, sos = D[f"E{iE}_Y"], D[f"E{iE}_PY"], D[f"E{iE}_sos"]
        M = methods(E)
        yy, pp = np.meshgrid(np.linspace(Y.min(), Y.max(), 300), np.linspace(PY.min(), PY.max(), 300))
        ke = 2 * (E - phi_hh(0.0, yy)) - pp ** 2
        Wg = np.stack([np.zeros_like(yy), yy, np.sqrt(np.maximum(ke, 0)), pp], -1)
        for c, nm in enumerate(shown + [None]):
            a = ax[r, c]
            a.plot(sos[:, 0], sos[:, 1], ",", color="k", alpha=0.7)
            if nm:
                Fg = np.where(ke > 0, M[nm](Wg.reshape(-1, 4)).reshape(yy.shape), np.nan)
                a.contour(yy, pp, Fg, levels=30, linewidths=0.7, colors=[col[nm]])
                a.set_title(f"E = {E:.4f}: level curves of {LABEL[nm]}\nover the true HH section (black)",
                            fontsize=10)
            else:
                a.set_title(f"E = {E:.4f}: true HH section alone", fontsize=10)
            a.set_xlabel(ps.SECTION_Y)
            if c == 0:
                a.set_ylabel(ps.SECTION_PY)
            a.grid(False)
    fig.legend(handles=[Line2D([], [], color="k", marker=".", ls="", label=f"HH section points "
                               f"(every {SECTION_EVERY}th orbit of the {N_GRID}×{N_GRID} launch grid)"),
                        Line2D([], [], color=col[shown[0]], label="level curves of the oscillator integral G₈ "
                               "(30 equally spaced values)"),
                        Line2D([], [], color=col[shown[1]], label="level curves of Toda's first-order J₁′ "
                               "(30 equally spaced values)")],
               loc="lower center", ncol=3, frameon=False, fontsize=9)
    fig.suptitle("What each theory predicts the HH section looks like: an integral's level curves are its "
                 "predicted invariant curves.\nWhere they follow the black HH curves, the theory is right "
                 "(islands, loops, X points).", fontsize=11)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(ROOT / "figures" / "compare_integrals_sections.png", dpi=110)
    plt.close(fig)


def plot():
    ps.use()
    D = np.load(DATA)
    plot_fraction(read_rows())
    plot_maps(D)
    plot_sections(D)


if __name__ == "__main__":
    if "--plot" not in sys.argv:
        compute()
    plot()

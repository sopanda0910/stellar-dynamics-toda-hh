"""Item 5: how chaos grows along paths from Toda (integrable) to HH.

Paths (todahh/family.py):
  truncation  N = inf (Toda), 10, 8, 7, 6, 5, 4, 3 (= HH): Taylor order of Toda's exponentials
  mixing      Phi_lam = Phi_Toda + lam * Delta, lam = 0 (Toda) ... 1 (HH),
              Delta = Phi_HH - Phi_Toda

At each E (below HH's escape energy 1/6, so every potential is bound) a
SALI chaos map of the x=0 section gives
  * chaotic area fraction of the section (area-preserving map => fraction of
    the invariant measure on the section);
  * lambda_sea (called chi in the figures, to avoid a clash with the mixing
    strength lambda): median finite-time Lyapunov exponent of the chaotic pixels;
  * stickiness proxy: fraction of chaotic pixels needing > 40 Lyapunov times
    to be detected (as in scripts/stickiness.py).

Writes results/toda_to_hh.txt, figures/05_origin_of_chaos/toda_to_hh_maps__{mixing,truncation}.png,
figures/05_origin_of_chaos/toda_to_hh_scaling__{mixing,truncation}.png.  Chaos maps cached in results/.

Usage:
  python scripts/toda_to_hh.py              full run (14 worker processes; maps are
                                            taken from the cache when present)
  python scripts/toda_to_hh.py --plot-only  redraw both figures from
                                            results/toda_to_hh.txt + cached maps only
                                            (never integrates an orbit; ~1 min)
Documentation: docs/sections/toda_to_hh.md
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh.family import register, name_trunc, name_mix  # noqa: E402
from todahh.grid import chaos_map_cached  # noqa: E402
from todahh import plotstyle as ps  # noqa: E402

ENERGIES = [1 / 12, 0.125, 0.15, 0.163]
LAMS = list(np.round(np.arange(0, 1.0001, 0.05), 3))
NS = [3, 4, 5, 6, 7, 8, 10]           # plus Toda itself (N = inf)
N_MAP, T_MAP = 100, 3000.0
N_LYAP = 40

E_LABEL = {1 / 12: "E = 1/12", 0.125: "E = 0.125", 0.15: "E = 0.150", 0.163: "E = 0.163"}
E_MARK = {1 / 12: "o", 0.125: "s", 0.15: "^", 0.163: "D"}
LAM_LABEL = "mixing strength λ   (Φ = Φ_Toda + λ(Φ_HH − Φ_Toda);  0 = Toda, 1 = HH)"
N_LABEL = "Taylor order N kept in Toda's exponentials  (N = 3 is HH)"
FRAC_LABEL = "chaotic fraction of the section"
CHI_LABEL = "Lyapunov exponent χ of the chaotic sea\n(median over chaotic orbits, per unit time)"
FLOOR = 3e-5      # where exact zeros are drawn on log axes (1 pixel of a 100² map ≈ 1.3e-4)


def pot_name(path, p):
    if path == "mix":
        return "toda" if p == 0 else "hh" if p == 1 else name_mix(p)
    return "toda" if p == np.inf else "hh" if p == 3 else name_trunc(int(p))


def tasks():
    out = []
    for E in ENERGIES:
        out += [(E, "mix", l) for l in LAMS]
        out += [(E, "trunc", N) for N in NS if N != 3] + [(E, "trunc", np.inf)]
    # drop duplicates (toda / hh appear on both paths)
    seen, uniq = set(), []
    for E, path, p in out:
        key = (E, pot_name(path, p))
        if key not in seen:
            seen.add(key)
            uniq.append((E, path, p))
    return uniq


def metrics(cm):
    chaotic = cm["chaotic"][cm["mask"]].astype(bool)
    frac = chaotic.mean()
    if chaotic.sum() >= 5:
        lam = np.median(cm["mlce"][cm["mask"]][chaotic])
        tch = cm["t_chaos"][cm["mask"]][chaotic]
        slow = np.mean(lam * tch > N_LYAP)
    else:
        lam, slow = np.nan, np.nan
    return frac, lam, slow


def work(task):
    E, path, p = task
    name = pot_name(path, p)
    if name not in ("toda", "hh"):
        register(name)
    cm = chaos_map_cached(E, pot=name, n=N_MAP, t_end=T_MAP)
    frac, lam, slow = metrics(cm)
    print(f"E={E:.4f} {name:9s} chaotic={frac:.4f} lambda={lam:.4f} slow={slow:.3f} "
          f"max dE={cm['max_dE']:.1e}", flush=True)
    return dict(E=E, name=name, chaotic=frac, lam=lam, slow=slow)


def cache_file(E, name):
    return ROOT / "results" / f"chaosmap_{name}_E{E:.5f}_n{N_MAP}_T{T_MAP:g}.npz"


def load(E, name, cached_only=True):
    """Chaos map from the cache. With cached_only (the default, used by plot)
    a missing cache file is an error rather than a fresh computation."""
    if cached_only and not cache_file(E, name).exists():
        raise FileNotFoundError(f"{cache_file(E, name)} missing: run without --plot-only")
    if name not in ("toda", "hh"):
        register(name)
    return chaos_map_cached(E, pot=name, n=N_MAP, t_end=T_MAP)


def load_results(path=ROOT / "results" / "toda_to_hh.txt"):
    """Read results/toda_to_hh.txt back into the list of dicts main() makes."""
    res = []
    for line in open(path, encoding="utf-8"):
        if line.startswith("#") or not line.strip():
            continue
        E, name, frac, lam, slow = line.split()
        E = float(E)
        E = min(ENERGIES, key=lambda e: abs(e - E))      # 0.08333 -> 1/12 exactly
        res.append(dict(E=E, name=name, chaotic=float(frac), lam=float(lam), slow=float(slow)))
    return res


def _zero_band(a, lo=FLOOR):
    """Log y axis whose bottom strip shows exact zeros (drawn at `lo`)."""
    a.set_yscale("log")
    a.set_ylim(lo / 2, 1.5)
    a.axhspan(lo / 2, lo * 1.8, color="0.92", zorder=0)
    a.set_yticks([lo, 1e-4, 1e-3, 1e-2, 1e-1, 1])
    a.set_yticklabels(["0", "10⁻⁴", "10⁻³", "10⁻²", "10⁻¹", "1"])
    a.minorticks_off()


def energy_colorbar(fig, ax, label, **kw):
    """ps.energy_colorbar (same colours, same 0.02 ... 1/6 range) with colorbar kwargs."""
    import matplotlib as mpl
    cmap = mpl.colors.LinearSegmentedColormap.from_list(
        "e", [plt.get_cmap(ps.ENERGY_CMAP)(t) for t in np.linspace(0.08, 0.92, 64)])
    sm = mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(0.02, ps.E_MAX), cmap=cmap)
    return fig.colorbar(sm, ax=ax, label=label, **kw)


def plot_scaling(res):
    """toda_to_hh_scaling__mixing.png (2x2, mixing path) and
    toda_to_hh_scaling__truncation.png (1 panel, truncation path)."""
    from matplotlib.lines import Line2D
    get = {(r["E"], r["name"]): r for r in res}
    lam_arr = np.array(LAMS)
    # number of chaotic pixels behind each mixing-path point (for the stickiness panel)
    nchaos = {}
    for E in ENERGIES:
        for l in LAMS:
            cm = load(E, pot_name("mix", l))
            nchaos[(E, l)] = int(np.nansum(cm["chaotic"][cm["mask"]]))

    # ---------------- mixing path
    fig, ax = plt.subplots(2, 2, figsize=(13, 9.4), layout="constrained")
    for E in ENERGIES:
        c, mk = ps.energy_color(E), E_MARK[E]
        kw = dict(color=c, marker=mk, ms=5, lw=1.4)
        m = [get[(E, pot_name("mix", l))] for l in LAMS]
        f = np.array([r["chaotic"] for r in m])
        ax[0, 0].plot(LAMS, f, label=E_LABEL[E], **kw)
        ok = (lam_arr > 0) & (f > 0)
        ax[0, 1].plot(1 / np.sqrt(lam_arr[ok]), f[ok], **kw)
        ax[1, 0].plot(LAMS, [r["lam"] for r in m], **kw)
        # stickiness: hollow markers where < 50 chaotic pixels make the fraction noisy
        sl = np.array([r["slow"] for r in m])
        nc = np.array([nchaos[(E, l)] for l in LAMS])
        ax[1, 1].plot(LAMS, sl, color=c, lw=1.0, alpha=0.6)
        good = nc >= 50
        ax[1, 1].plot(lam_arr[good], sl[good], ls="none", marker=mk, ms=5.5, color=c)
        ax[1, 1].plot(lam_arr[~good], sl[~good], ls="none", marker=mk, ms=5.5, mfc="white", color=c)

    a = ax[0, 0]
    a.set(xlabel=LAM_LABEL, ylabel=FRAC_LABEL,
          title="(a) Chaotic fraction vs mixing strength λ")
    a.legend(title="energy E of Φ_λ", loc="upper left")

    a = ax[0, 1]
    a.set_yscale("log")
    a.set(xlabel="1/√λ   (λ = 1, HH, at the left edge; weaker perturbation to the right)",
          ylabel=FRAC_LABEL + "  (log scale; zeros not shown)",
          title="(b) Is the chaos exponentially small in 1/√λ?  (straight line = yes)")
    a.set_ylim(1.5e-6, 1.5)

    a = ax[1, 0]
    a.set(xlabel=LAM_LABEL, ylabel=CHI_LABEL,
          title="(c) Lyapunov exponent χ of the chaotic sea  (maps with ≥ 5 chaotic orbits)")
    a.set_xlim(-0.03, 1.03)

    a = ax[1, 1]
    a.set(xlabel=LAM_LABEL,
          ylabel=f"fraction of chaotic orbits needing\n> {N_LYAP} Lyapunov times (40/χ) to be detected",
          title="(d) Stickiness proxy: slow-to-detect chaotic orbits")
    a.set_xlim(-0.03, 1.03)
    a.legend(handles=[Line2D([], [], ls="none", marker="o", color="0.3", label="≥ 50 chaotic orbits"),
                      Line2D([], [], ls="none", marker="o", color="0.3", mfc="white",
                             label="< 50 chaotic orbits (noisy)")], loc="upper left")
    fig.suptitle("Mixing path Φ_λ = Φ_Toda + λ(Φ_HH − Φ_Toda), from Toda (λ = 0) to Hénon–Heiles (λ = 1): "
                 "how chaos grows\n"
                 f"numerical orbits: SALI chaos maps of the section x = 0, p_x > 0, {N_MAP}×{N_MAP} launch points, "
                 f"integrated to t = {T_MAP:g}", fontsize=12)
    fig.savefig(ps.figpath("toda_to_hh_scaling__mixing.png"), dpi=125)
    plt.close(fig)

    # ---------------- truncation path
    fig, a = plt.subplots(figsize=(7.6, 5.4), layout="constrained")
    for E in ENERGIES:
        t = [get[(E, pot_name("trunc", N))] for N in NS] + [get[(E, "toda")]]
        xN = np.array(NS + [12.5])                          # Toda drawn at x = 12.5
        fr = np.array([r["chaotic"] for r in t])
        a.plot(xN, np.where(fr > 0, fr, FLOOR), color=ps.energy_color(E), marker=E_MARK[E], ms=5, lw=1.4,
               label=E_LABEL[E])
    a.set_xticks(NS + [12.5])
    a.set_xticklabels(["3\nHH"] + [str(n) for n in NS[1:]] + ["∞\nToda"])
    a.set_xlabel(N_LABEL)
    a.set_xlim(13.2, 2.4)               # Toda on the left, HH on the right
    _zero_band(a)
    a.set(ylabel=FRAC_LABEL + "\n(log scale; grey band = exactly 0)",
          title="Chaotic fraction vs Taylor order N of Toda's exponentials")
    a.legend(title="energy E of Φ_N", loc="center left")
    fig.suptitle("Truncation path Φ_N = Toda's Taylor series up to order N (N = 3 is Hénon–Heiles)\n"
                 f"numerical orbits: SALI chaos maps of the section x = 0, p_x > 0, {N_MAP}×{N_MAP}, t = {T_MAP:g}",
                 fontsize=11)
    fig.savefig(ps.figpath("toda_to_hh_scaling__truncation.png"), dpi=125)
    plt.close(fig)


def _map_grid(res, path, cols, fname, suptitle):
    """One row per energy, one column per potential along `path`; log10 SALI section maps."""
    get = {(r["E"], r["name"]): r for r in res}
    nc = len(cols)
    fig, ax = plt.subplots(len(ENERGIES), nc, figsize=(2.15 * nc + 1.4, 2.3 * len(ENERGIES) + 1.3),
                           layout="constrained", squeeze=False)
    im = None
    for r, E in enumerate(ENERGIES):
        cms = [load(E, pot_name(path, p)) for p, _ in cols]
        y0 = min(cm["Y"].min() for cm in cms)
        y1 = max(cm["Y"].max() for cm in cms)
        p1 = max(cm["PY"].max() for cm in cms)
        for c, ((p, lab), cm) in enumerate(zip(cols, cms)):
            a = ax[r, c]
            im = ps.sali_image(a, cm)
            a.set_xlim(y0, y1)
            a.set_ylim(-p1, p1)
            a.grid(False)
            a.tick_params(labelsize=7, length=2)
            a.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4))
            if c > 0:
                a.set_yticklabels([])
            else:
                a.set_ylabel(f"{E_LABEL[E]}\n\np_y", fontsize=9)
            if r == len(ENERGIES) - 1:          # x ticks on every row: the y range differs between rows
                a.set_xlabel("y", fontsize=9, labelpad=0)
            if r == 0:
                a.set_title(lab, fontsize=9)
            frac = get[(E, pot_name(path, p))]["chaotic"]
            fs = f"{frac:.0%}" if frac >= 0.01 or frac == 0 else "<1%"
            a.text(0.03, 0.97, fs, transform=a.transAxes, va="top", fontsize=7.5,
                   bbox=dict(fc="w", ec="none", alpha=0.8, pad=1.2))
    ps.sali_colorbar(fig, im, ax, shrink=0.5, aspect=30)
    fig.suptitle(suptitle, fontsize=11.5)
    fig.savefig(ps.figpath(fname), dpi=110)
    plt.close(fig)


def plot_maps(res):
    """toda_to_hh_maps__mixing.png and toda_to_hh_maps__truncation.png."""
    common = ("numerical orbits: log₁₀ SALI on the section x = 0, p_x > 0 (horizontal y, vertical p_y), "
              f"{N_MAP}×{N_MAP} launch points to t = {T_MAP:g}; black = chaotic, cream = regular.\n"
              "Rows: energy E of the potential; columns share axes within a row. "
              "Corner number: chaotic fraction of the section.")
    mix_cols = [(l, f"λ = {l:g}" + ("  (Toda)" if l == 0 else "  (HH)" if l == 1 else ""))
                for l in [0.0, 0.2, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]]
    _map_grid(res, "mix", mix_cols, "toda_to_hh_maps__mixing.png",
              "Where on the section does chaos appear along the mixing path "
              "Φ_λ = Φ_Toda + λ(Φ_HH − Φ_Toda)?\n" + common)
    trunc_cols = [(N, "N = ∞  (Toda)" if N == np.inf else "N = 3  (HH)" if N == 3 else f"N = {N}")
                  for N in [np.inf, 10, 8, 7, 6, 5, 4, 3]]
    _map_grid(res, "trunc", trunc_cols, "toda_to_hh_maps__truncation.png",
              "Truncation path: Toda's exponentials cut at Taylor order N (N = 3 is HH). "
              "Is there chaos for any N ≥ 4?\n" + common)


def plot(res):
    ps.use()
    plot_scaling(res)
    plot_maps(res)


def main():
    if "--plot-only" in sys.argv:
        plot(load_results())
        return
    from multiprocessing import Pool
    with Pool(14) as pool:
        res = pool.map(work, tasks(), chunksize=1)
    with open(ROOT / "results" / "toda_to_hh.txt", "w") as f:
        f.write("# E potential chaotic_fraction lambda_sea slow_detect_frac\n")
        for r in res:
            f.write(f"{r['E']:.5f} {r['name']} {r['chaotic']:.5f} {r['lam']:.5f} {r['slow']:.4f}\n")
    plot(res)


if __name__ == "__main__":
    main()

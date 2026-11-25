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

Writes results/toda_to_hh.txt, figures/toda_to_hh_maps.png,
figures/toda_to_hh_scaling.png.  Chaos maps cached in results/.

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
    get = {(r["E"], r["name"]): r for r in res}
    lam_arr = np.array(LAMS)
    # number of chaotic pixels behind each mixing-path point (for the stickiness panel)
    nchaos = {}
    for E in ENERGIES:
        for l in LAMS:
            cm = load(E, pot_name("mix", l))
            nchaos[(E, l)] = int(np.nansum(cm["chaotic"][cm["mask"]]))

    fig, ax = plt.subplots(2, 3, figsize=(16, 9.6), layout="constrained")
    for E in ENERGIES:
        c, mk = ps.energy_color(E), E_MARK[E]
        kw = dict(color=c, marker=mk, ms=5, lw=1.4)
        m = [get[(E, pot_name("mix", l))] for l in LAMS]
        f = np.array([r["chaotic"] for r in m])
        ax[0, 0].plot(LAMS, f, label=E_LABEL[E], **kw)
        ok = (lam_arr > 0) & (f > 0)
        ax[0, 1].plot(1 / np.sqrt(lam_arr[ok]), f[ok], **kw)
        ax[0, 2].plot(LAMS, [r["lam"] for r in m], **kw)
        # stickiness: hollow markers where < 50 chaotic pixels make the fraction noisy
        sl = np.array([r["slow"] for r in m])
        nc = np.array([nchaos[(E, l)] for l in LAMS])
        ax[1, 0].plot(LAMS, sl, color=c, lw=1.0, alpha=0.6)
        good = nc >= 50
        ax[1, 0].plot(lam_arr[good], sl[good], ls="none", marker=mk, ms=5.5, color=c)
        ax[1, 0].plot(lam_arr[~good], sl[~good], ls="none", marker=mk, ms=5.5, mfc="white", color=c)

        # truncation path: x = N, Toda drawn at x = 12.5
        t = [get[(E, pot_name("trunc", N))] for N in NS] + [get[(E, "toda")]]
        xN = np.array(NS + [12.5])
        fr = np.array([r["chaotic"] for r in t])
        ax[1, 1].plot(xN, np.where(fr > 0, fr, FLOOR), **kw)
        lam_t = np.array([r["lam"] for r in t], float)
        ax[1, 2].plot(xN[np.isfinite(lam_t)], lam_t[np.isfinite(lam_t)], ls="none", **kw)

    a = ax[0, 0]
    a.set(xlabel=LAM_LABEL, ylabel=FRAC_LABEL,
          title="(a) Mixing path: chaotic fraction vs perturbation strength")
    a.legend(title="energy", loc="upper left")
    a.text(0.03, 0.62, "Toda (λ = 0) is integrable: no chaos.\n"
           "First chaotic pixels at λ = 0.85 (E = 1/12),\n0.5 (E = 0.125), 0.35 (E = 0.150; none\n"
           "again at 0.4), 0.4 (E = 0.163)",
           transform=a.transAxes, fontsize=8, va="top", color="0.25")

    a = ax[0, 1]
    a.set_yscale("log")
    a.set(xlabel="1/√λ   (λ = mixing strength; λ = 1 is HH at the left edge)",
          ylabel=FRAC_LABEL + "  (log scale)",
          title="(b) Small-λ test: is the chaos exponentially small in 1/√λ?")
    a.text(0.03, 0.03,
           "Separatrix chaotic layers in a near-integrable system have\n"
           "width ∝ exp(−c/√λ) (resonance libration frequency ∝ √λ).\n"
           "If the chaos is such thin layers, each curve is a straight\n"
           "line here, slope ∝ −c. Curvature or a sudden drop means\n"
           "another regime (overlapping resonances, or the grid's\n"
           "1-pixel resolution ≈ 1.3×10⁻⁴). Zeros are not shown.",
           transform=a.transAxes, ha="left", va="bottom", fontsize=7.8, color="0.2",
           bbox=dict(fc="white", ec="0.8", alpha=0.9))
    a.set_ylim(1.5e-6, 1.5)

    a = ax[0, 2]
    a.set(xlabel=LAM_LABEL, ylabel=CHI_LABEL,
          title="(c) Mixing path: how fast orbits in the sea diverge")
    a.set_xlim(-0.03, 1.03)
    a.text(0.03, 0.97, "only points with ≥ 5 chaotic pixels;\n"
           "regular orbits' finite-time exponent\ndecays as ln t / t ≈ 0.003 at T = 3000",
           transform=a.transAxes, fontsize=8, va="top", color="0.25")

    a = ax[1, 0]
    a.set(xlabel=LAM_LABEL,
          ylabel=f"fraction of chaotic orbits needing\n> {N_LYAP} Lyapunov times (40/χ) to be detected",
          title="(d) Mixing path: stickiness proxy")
    a.set_xlim(-0.03, 1.03)
    a.text(0.03, 0.97, "high = many chaotic orbits stay trapped near\nisland edges "
           "(look regular) for a long time\n○ hollow: < 50 chaotic pixels (noisy)",
           transform=a.transAxes, fontsize=8, va="top", color="0.25")

    for a in ax[1, 1:]:
        a.set_xticks(NS + [12.5])
        a.set_xticklabels([str(n) for n in NS] + ["∞\nToda"])
        a.set_xlabel(N_LABEL)
        a.set_xlim(13.2, 2.4)               # Toda on the left, HH on the right, as in (a)
    a = ax[1, 1]
    _zero_band(a)
    a.set(ylabel=FRAC_LABEL + "\n(log scale; grey band = exactly 0)",
          title="(e) Truncation path: chaotic fraction vs Taylor order")
    a.text(0.5, 0.62, "Every truncation N ≥ 4 is regular at all E < 1/6;\n"
           "only N = 5 shows 2–4 chaotic pixels (of ≈ 7500)\nat E = 0.150 and 0.163.\n"
           "Chaos needs higher E for N ≥ 4: see toda_to_hh_order.png",
           transform=a.transAxes, ha="center", fontsize=8, color="0.25",
           bbox=dict(fc="white", ec="0.8", alpha=0.9))
    a = ax[1, 2]
    a.set(ylabel=CHI_LABEL, title="(f) Truncation path: Lyapunov exponent of the sea")
    a.set_ylim(0, 0.135)
    a.text(0.5, 0.5, "Only N = 3 (HH) has a chaotic sea at these energies;\n"
           "for N ≥ 4 there are no (or < 5) chaotic orbits,\nso χ is undefined.",
           transform=a.transAxes, ha="center", fontsize=8, color="0.25")

    cb = energy_colorbar(fig, ax, label="energy E  (colour of every curve)", shrink=0.5, aspect=22)
    cb.set_ticks(ENERGIES)
    cb.set_ticklabels(["1/12", "0.125", "0.150", "0.163"])
    fig.suptitle("How does chaos grow between Toda (integrable) and Hénon–Heiles?  "
                 "Two paths at four energies — mixing (a–d) and Taylor truncation (e–f)\n"
                 f"SALI chaos maps of the x = 0 section, {N_MAP}×{N_MAP} initial conditions, "
                 f"integrated to T = {T_MAP:g}", fontsize=12)
    fig.savefig(ROOT / "figures" / "toda_to_hh_scaling.png", dpi=125)
    plt.close(fig)


def plot_maps(res):
    get = {(r["E"], r["name"]): r for r in res}
    show_l = [0.0, 0.2, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
    show_N = [np.inf, 10, 8, 7, 6, 5, 4]
    nc = len(show_l)
    fig, ax = plt.subplots(len(ENERGIES) * 2, nc, figsize=(2.35 * nc + 1.6, 2.45 * 2 * len(ENERGIES) + 1.2),
                           layout="constrained")
    im = None
    for r, E in enumerate(ENERGIES):
        cms = {}
        for c in range(nc):
            for k, (path, p) in enumerate([("mix", show_l[c]),
                                           ("trunc", show_N[c] if c < len(show_N) else None)]):
                if p is not None:
                    cms[(k, c)] = (path, p, load(E, pot_name(path, p)))
        # same axes for every panel at one energy
        y0 = min(cm["Y"].min() for *_, cm in cms.values())
        y1 = max(cm["Y"].max() for *_, cm in cms.values())
        p1 = max(cm["PY"].max() for *_, cm in cms.values())
        for c in range(nc):
            for k in range(2):
                a = ax[2 * r + k, c]
                if (k, c) not in cms:
                    a.axis("off")
                    continue
                path, p, cm = cms[(k, c)]
                im = ps.sali_image(a, cm)
                a.set_xlim(y0, y1)
                a.set_ylim(-p1, p1)
                a.grid(False)
                a.tick_params(labelsize=7, length=2)
                a.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4))
                if c > 0:
                    a.set_yticklabels([])
                else:
                    a.set_ylabel("p_y", fontsize=8)
                if k == 0:
                    a.set_xticklabels([])
                else:
                    a.set_xlabel("y", fontsize=8, labelpad=0)
                frac = get[(E, pot_name(path, p))]["chaotic"]
                fs = f"{frac:.0%}" if frac >= 0.01 or frac == 0 else "<1%"
                lab = (f"λ = {p:g}" + ("  (Toda)" if p == 0 else "  (HH)" if p == 1 else "")
                       if path == "mix" else ("N = ∞  (Toda)" if p == np.inf else f"N = {int(p)}"))
                a.set_title(f"{lab}:  {fs} chaotic", fontsize=8, pad=2)
        # row labels and an explanatory note in the empty slots of the truncation row
        ax[2 * r, 0].annotate(f"{E_LABEL[E]}\nmixing path", xy=(-0.42, 0.5), xycoords="axes fraction",
                              rotation=90, ha="center", va="center", fontsize=9.5, weight="bold")
        ax[2 * r + 1, 0].annotate(f"{E_LABEL[E]}\ntruncation path", xy=(-0.42, 0.5),
                                  xycoords="axes fraction", rotation=90, ha="center", va="center",
                                  fontsize=9.5, weight="bold")
        ax[2 * r + 1, len(show_N)].text(
            0.05, 0.5, f"{E_LABEL[E]}\n\nTop row: Φ = Φ_Toda + λ(Φ_HH − Φ_Toda)\n"
            "Bottom row: Toda's exponentials\ncut at Taylor order N\n\n"
            "N = 3 would be HH: the\nλ = 1 panel above",
            transform=ax[2 * r + 1, len(show_N)].transAxes, fontsize=8, va="center", color="0.2")
    ps.sali_colorbar(fig, im, ax, shrink=0.35, aspect=30)
    fig.suptitle("Where on the section does chaos appear between Toda and Hénon–Heiles?\n"
                 "Each panel: log₁₀ SALI over the x = 0, p_x > 0 section (horizontal y, vertical p_y; "
                 "same axes along a row pair). Black = chaotic, light = regular.\n"
                 f"{N_MAP}×{N_MAP} initial conditions, T = {T_MAP:g}; panel title gives the chaotic area "
                 "fraction. Orange arcs in regular panels: SALI lowered (10⁻³–10⁻²) but far above the chaos threshold.",
                 fontsize=11.5)
    fig.savefig(ROOT / "figures" / "toda_to_hh_maps.png", dpi=110)
    plt.close(fig)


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

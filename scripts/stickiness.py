"""Stickiness vs energy.

Hypothesis (user): as E grows, resonances overlap more (Chirikov), the sea
grows, and the time a chaotic orbit spends stuck near one resonance before
moving to another should *fall*.

Physical picture: chaotic orbits stick to island boundaries because the
broken KAM tori around them (cantori) are leaky barriers; the flux through a
cantorus grows with the size of its gaps, i.e. with the perturbation (E).
So trapping times should shrink with E, although power-law tails survive as
long as islands-around-islands exist.

Measurements, for each E (long orbits from scripts/make_data.py):
 * core = the half of the main chaotic component farthest from any island
   (distance quantile, so the definition scales with the sea at every E);
 * an excursion = maximal run of consecutive crossings outside the core;
   trapping time tau = time from last core crossing to the next one;
 * each long excursion (tau > TAU_LONG) is attributed to the island it spent
   most crossings next to; flight time = time in between long excursions.
 * independent check from the chaos maps: survival of the chaos-detection
   time t_chaos (first time SALI < 1e-8) over the main component.

Structure: analyse(E) does all the numbers for one energy (a few seconds,
reads only saved data); plot_summary() and plot_zones() only draw.

Writes figures/stickiness__{trapping,lyapunov}.png, figures/08_stickiness/sticky_zones.png, results/stickiness.txt
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh.sea import load, SeaGeometry  # noqa: E402
from todahh import plotstyle as ps        # noqa: E402

ENERGIES = [0.105, 0.115, 0.125, 0.135, 0.145, 0.155, 0.163]
TAU_LONG = 300.0   # "long" excursion: ~50 orbital periods
CORE_Q = 0.5       # core = pixels with distance-to-island above this quantile
N_LYAP = 40        # "slow to detect": still SALI > 1e-8 after this many Lyapunov times

HEADER = ("E regular_frac core_dist mean_tau median_tau sticky_time_frac "
          "long_per_1e4 median_flight gamma n_tail island_switch_frac sticky_frac_sem "
          "slow_detect_frac lambda_sea")


def excursions(d, geo, core):
    """Per orbit: list of (orbit, t_start, t_end, island_label, [crossing indices])."""
    i_pix, j_pix = geo.pixel(d["y"], d["py"])
    in_core = core[i_pix, j_pix]
    near = geo.near[i_pix, j_pix]
    out = []
    for k in np.unique(d["i"]):
        idx = np.nonzero(d["i"] == k)[0]
        c = in_core[idx]
        t = d["t"][idx]
        # boundaries of runs of ~core
        edges = np.diff(np.concatenate([[1], c.astype(int), [1]]))
        starts = np.nonzero(edges == -1)[0]  # first non-core crossing
        ends = np.nonzero(edges == 1)[0]     # first core crossing after run
        for s, e in zip(starts, ends):
            if s == 0 or e >= len(idx):
                continue  # censored at either end of the record
            seg = idx[s:e]
            lab = np.bincount(near[seg]).argmax() if len(seg) else 0
            out.append((k, t[s - 1], t[e], lab, seg))
    return out


def tail_exponent(tau, tmin):
    """Hill/MLE estimate of gamma for P(tau > t) ~ t^-gamma, t > tmin."""
    x = tau[tau > tmin]
    if len(x) < 15:
        return np.nan, len(x)
    return len(x) / np.log(x / tmin).sum(), len(x)


def analyse(E):
    """All stickiness numbers for one energy. Returns a dict (row = results line)."""
    d, cm = load(E)
    geo = SeaGeometry(cm, d["component"])
    dist_in = geo.dist[geo.comp]
    thr = np.quantile(dist_in, CORE_Q)
    core = geo.comp & (geo.dist >= thr)
    ex = excursions(d, geo, core)
    tau = np.array([e[2] - e[1] for e in ex])
    T_total = d["T"] * len(np.unique(d["i"]))

    long = tau > TAU_LONG
    sticky_frac = tau[long].sum() / T_total          # fraction of all time in long traps
    gamma, ntail = tail_exponent(tau, TAU_LONG)
    # flight times: gaps between consecutive long excursions of the same orbit
    flights, switches = [], 0
    lex = [e for e in ex if e[2] - e[1] > TAU_LONG]
    for k in np.unique(d["i"]):
        ek = sorted([e for e in lex if e[0] == k], key=lambda e: e[1])
        for a, b in zip(ek[:-1], ek[1:]):
            flights.append(b[1] - a[2])
            switches += a[3] != b[3]
    flights = np.array(flights)
    n_long = long.sum()
    # per-orbit sticky fraction -> error bar from the 16 independent orbits
    per_orbit = np.array([sum(e[2] - e[1] for e in lex if e[0] == k) / d["T"]
                          for k in np.unique(d["i"])])
    sf_sem = per_orbit.std(ddof=1) / np.sqrt(len(per_orbit))
    # chaos-detection time in units of the Lyapunov time of this energy's sea
    tch_all = cm["t_chaos"][geo.comp]
    fin = np.isfinite(tch_all)
    lam_E = np.median(cm["mlce"][geo.comp][fin])
    slow_frac = np.mean(lam_E * tch_all[fin] > N_LYAP)
    row = (E, cm["regular_fraction"], thr * geo.dy, np.mean(tau), np.median(tau),
           sticky_frac, n_long / T_total * 1e4, np.median(flights) if len(flights) else np.nan,
           gamma, ntail, switches / max(len(flights), 1), sf_sem, slow_frac, lam_E)
    print(f"E={E}: regular={cm['regular_fraction']:.3f} excursions={len(tau)} "
          f"mean tau={np.mean(tau):.1f} long={n_long} sticky time frac={sticky_frac:.3f} "
          f"± {sf_sem:.3f} median flight={row[7]:.0f} gamma={gamma:.2f}(n={ntail}) "
          f"lambda={lam_E:.4f} slow-detect(>{N_LYAP} Lyap times)={slow_frac:.3f}", flush=True)
    seg = np.concatenate([e[4] for e in lex]) if lex else np.array([], int)
    return dict(E=E, row=row, tau=tau, geo=geo, core=core, y_long=d["y"][seg],
                py_long=d["py"][seg], tch_lyap=np.sort(lam_E * tch_all[fin]))


def plot_summary(res, R):
    """stickiness__trapping.png (trapping-time tails; stickiness vs E) and
    stickiness__lyapunov.png (Lyapunov exponent of the sea; chaos-detection times in Lyapunov units)."""
    ps.use()
    gam = {r[0]: r[8] for r in R}
    src = ("Hénon–Heiles, numerical orbits: 16 chaotic orbits × t = 10⁵ per energy, crossings of the section "
           "x = 0, p_x > 0")

    # ---------------- trapping times and stickiness vs E
    fig, ax = plt.subplots(1, 2, figsize=(14, 5.8), layout="constrained")
    a = ax[0]
    for r in res:
        ts = np.sort(r["tau"])
        S = 1.0 - np.arange(len(ts)) / len(ts)
        g = gam[r["E"]]
        lab = f"E = {r['E']}" + (f"   γ = {g:.2f}" if np.isfinite(g) else "   (no τ > 300)")
        a.loglog(ts, S, "-", color=ps.energy_color(r["E"]), lw=1.4, label=lab)
    tt = np.logspace(np.log10(TAU_LONG), 4, 20)
    a.loglog(tt, 0.3 * (tt / TAU_LONG) ** -1.5, "k--", lw=1, label="guide: slope −1.5")
    a.axvline(TAU_LONG, color="0.4", lw=0.8, ls=":")
    a.set_xlabel("trapping time τ  (time outside the core of the sea, HH time units)")
    a.set_ylabel("P(τ' > τ)   fraction of excursions longer than τ")
    a.set_title(f"(a) Trapping-time distribution; γ = tail slope for τ > {TAU_LONG:g} (dotted)")
    a.legend(fontsize=7.5, loc="lower left", title="HH energy E", title_fontsize=8)

    a = ax[1]
    a.errorbar(R[1:, 0], R[1:, 5], yerr=R[1:, 11], fmt="o-", capsize=3, color="C0",
               label=f"time fraction in long traps (τ > {TAU_LONG:g}) ± 16-orbit scatter")
    a.plot(R[:1, 0], R[:1, 5], "o", mfc="white", color="C0",
           label="  (hollow: core definition fails, value not meaningful)")
    a.plot(R[:, 0], R[:, 12], "^-", color="C1",
           label=f"chaotic launch points needing > {N_LYAP} Lyapunov times to be detected")
    a.plot(R[:, 0], 1 - R[:, 1], "s--", color="0.5", label="chaotic area fraction of the section")
    a.set_xlabel("HH energy E")
    a.set_ylabel("fraction")
    a.set_ylim(-0.03, 1.28)
    a.set_title("(b) Two stickiness measures vs the size of the chaotic sea")
    h, l = a.get_legend_handles_labels()            # errorbar entry is listed last: put it first
    a.legend([h[k] for k in (3, 0, 1, 2)], [l[k] for k in (3, 0, 1, 2)], fontsize=7.5, loc="upper left")
    fig.suptitle("Does stickiness fall as the energy increases and the chaotic sea grows?\n" + src, fontsize=11.5)
    fig.savefig(ps.figpath("stickiness__trapping.png"), dpi=130, bbox_inches="tight")
    plt.close(fig)

    # ---------------- Lyapunov clock and chaos-detection times
    fig, ax = plt.subplots(1, 2, figsize=(14, 5.8), layout="constrained")
    a = ax[0]
    a.plot(R[:, 0], R[:, 13], "o-", color="k")
    for E, lam in zip(R[:, 0], R[:, 13]):
        a.annotate(f"1/λ = {1 / lam:.0f}", (E, lam), xytext=(8, -4), textcoords="offset points",
                   fontsize=7.5, ha="left", va="top")
    a.set_xlabel("HH energy E")
    a.set_ylabel("median finite-time Lyapunov exponent λ\nof the chaotic sea (t = 3000)")
    a.set_title("(a) Lyapunov exponent of the sea  (labels: Lyapunov time 1/λ)")

    a = ax[1]
    for r in res:
        tch = r["tch_lyap"]
        if len(tch):
            a.loglog(tch, 1 - np.arange(len(tch)) / len(tch), color=ps.energy_color(r["E"]),
                     lw=1.4, label=f"E = {r['E']}")
    a.axvline(N_LYAP, color="k", lw=0.8, ls=":")
    a.set_xlabel("λ · t_chaos   (time until SALI < 10⁻⁸, in Lyapunov times 1/λ)")
    a.set_ylabel("fraction of chaotic launch points\nnot yet detected as chaotic")
    a.set_title(f"(b) Chaos-detection times; dotted: {N_LYAP} Lyapunov times")
    a.legend(fontsize=7.5, loc="lower left", title="HH energy E", title_fontsize=8)
    fig.suptitle("The Lyapunov clock of the chaotic sea, and how long sticky launch points hide their chaos\n"
                 "Hénon–Heiles, numerical: SALI chaos map of the section x = 0, p_x > 0, 120 × 120 launch "
                 "points, t = 3000, main chaotic sea only", fontsize=11.5)
    fig.savefig(ps.figpath("stickiness__lyapunov.png"), dpi=130, bbox_inches="tight")
    plt.close(fig)


def plot_zones(res):
    """figures/08_stickiness/sticky_zones.png: where the crossings of long traps lie, one panel per E."""
    ps.use()
    ncol = 4
    fig, axs = plt.subplots(2, ncol, figsize=(17, 9), layout="constrained")
    axs = axs.ravel()
    vmax = max(1, max(np.histogram2d(r["y_long"], r["py_long"], bins=80)[0].max()
                      for r in res if len(r["y_long"])))
    norm = LogNorm(1, vmax)
    hist = None
    for a, r in zip(axs, res):
        geo = r["geo"]
        a.contourf(geo.Y, geo.PY, geo.obstacle.astype(float), levels=[0.5, 1.5], colors=["0.72"])
        a.contour(geo.Y, geo.PY, geo.mask.astype(float), levels=[0.5], colors="0.3", linewidths=0.6)
        a.contour(geo.Y, geo.PY, r["core"].astype(float), levels=[0.5], colors="#1f5fbf",
                  linewidths=0.7)
        if len(r["y_long"]):
            hist = a.hist2d(r["y_long"], r["py_long"], bins=80, cmin=1, cmap="inferno_r", norm=norm,
                            range=[[geo.Y.min(), geo.Y.max()], [geo.PY.min(), geo.PY.max()]])[3]
        sf = r["row"][5]
        a.set_title(f"E = {r['E']}:  {sf:.0%} of time in long traps" if r["E"] != 0.105
                    else f"E = {r['E']}:  no long traps found\n(sea too thin for the core definition)")
        a.set_xlabel(ps.SECTION_Y)
        a.set_ylabel(ps.SECTION_PY)
        a.grid(False)
    leg = axs[-1]
    leg.axis("off")
    leg.legend(handles=[Patch(color="0.72", label="regular islands (not in the main chaotic sea)"),
                        Patch(facecolor="white", edgecolor="0.6", label="main chaotic sea"),
                        Line2D([], [], color="#1f5fbf", lw=1,
                               label="boundary of the sea's 'core'\n(the half of the sea farthest "
                                     "from islands)"),
                        Line2D([], [], color="0.3", lw=0.8, label="energy surface boundary"),
                        Patch(color=plt.get_cmap("inferno_r")(0.6),
                              label=f"section crossings made during long\ntraps (τ > {TAU_LONG:g}); "
                                    "density: colour bar")],
               loc="upper left", fontsize=9, frameon=False)
    fig.suptitle("Where do chaotic orbits stick?  Section crossings made during long trapping episodes "
                 f"(τ > {TAU_LONG:g} outside the core of the sea)\n"
                 "Hénon–Heiles, numerical orbits (16 × t = 10⁵ per HH energy E), section x = 0, p_x > 0",
                 fontsize=12)
    if hist is not None:
        cax = leg.inset_axes([0.05, 0.12, 0.85, 0.06])
        fig.colorbar(hist, cax=cax, orientation="horizontal",
                     label="crossings made during long traps,\nper bin (80 × 80 bins; log scale)")
    fig.savefig(ps.figpath("sticky_zones.png"), dpi=120, bbox_inches="tight")
    plt.close(fig)


def main():
    res = []
    for E in ENERGIES:
        try:
            res.append(analyse(E))
        except FileNotFoundError:
            print(f"E={E}: data missing, skipped")
    R = np.array([r["row"] for r in res])
    np.savetxt(ROOT / "results" / "stickiness.txt", R, fmt="%.5g", header=HEADER)
    if len(R):
        plot_summary(res, R)
        plot_zones(res)


if __name__ == "__main__":
    main()

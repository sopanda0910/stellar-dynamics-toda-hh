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

Writes figures/stickiness.png, figures/sticky_zones.png, results/stickiness.txt
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh.sea import load, SeaGeometry  # noqa: E402

ENERGIES = [0.105, 0.115, 0.125, 0.135, 0.145, 0.155, 0.163]
TAU_LONG = 300.0   # "long" excursion: ~50 orbital periods
CORE_Q = 0.5       # core = pixels with distance-to-island above this quantile
N_LYAP = 40        # "slow to detect": still SALI > 1e-8 after this many Lyapunov times


def excursions(d, geo, core):
    """Per orbit: list of (t_start, t_end, island_label, [crossing indices])."""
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


def main():
    rows = []
    fig, ax = plt.subplots(2, 2, figsize=(12, 9))
    fz, az = plt.subplots(1, len(ENERGIES), figsize=(3.3 * len(ENERGIES), 3.6))
    col = plt.cm.viridis(np.linspace(0, 0.9, len(ENERGIES)))
    for c, E in enumerate(ENERGIES):
        try:
            d, cm = load(E)
        except FileNotFoundError:
            print(f"E={E}: data missing, skipped")
            continue
        geo = SeaGeometry(cm, d["component"])
        dist_in = geo.dist[geo.comp]
        thr = np.quantile(dist_in, CORE_Q)
        core = geo.comp & (geo.dist >= thr)
        ex = excursions(d, geo, core)
        tau = np.array([e[2] - e[1] for e in ex])
        T_total = d["T"] * len(np.unique(d["i"]))

        # --- (a) survival of trapping times
        ts = np.sort(tau)
        S = 1.0 - np.arange(len(ts)) / len(ts)
        ax[0, 0].loglog(ts, S, "-", color=col[c], label=f"E={E}")

        # --- statistics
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
        rows.append((E, cm["regular_fraction"], thr * geo.dy, np.mean(tau), np.median(tau),
                     sticky_frac, n_long / T_total * 1e4, np.median(flights) if len(flights) else np.nan,
                     gamma, ntail, switches / max(len(flights), 1), sf_sem, slow_frac, lam_E))
        print(f"E={E}: regular={cm['regular_fraction']:.3f} excursions={len(tau)} "
              f"mean tau={np.mean(tau):.1f} long={n_long} sticky time frac={sticky_frac:.3f} "
              f"± {sf_sem:.3f} median flight={rows[-1][7]:.0f} gamma={gamma:.2f}(n={ntail}) "
              f"lambda={lam_E:.4f} slow-detect(>{N_LYAP} Lyap times)={slow_frac:.3f}", flush=True)

        # --- sticky zones map: where crossings of long excursions sit
        seg = np.concatenate([e[4] for e in lex]) if lex else np.array([], int)
        a = az[c]
        a.contourf(geo.Y, geo.PY, geo.obstacle.astype(float), levels=[0.5, 1.5], colors=["0.7"])
        a.contour(geo.Y, geo.PY, core.astype(float), levels=[0.5], colors="k", linewidths=0.5)
        if len(seg):
            a.hist2d(d["y"][seg], d["py"][seg], bins=80, cmin=1, cmap="inferno_r",
                     range=[[geo.Y.min(), geo.Y.max()], [geo.PY.min(), geo.PY.max()]])
        a.set_title(f"E={E}  sticky {sticky_frac:.0%} of time")
        a.set_xlabel("y")

        # --- (d) chaos-detection time survival from the chaos map
        tch = np.sort(lam_E * tch_all[fin])
        if len(tch):
            ax[1, 1].loglog(tch, 1 - np.arange(len(tch)) / len(tch), color=col[c], label=f"E={E}")

    R = np.array(rows)
    if len(R):
        tt = np.logspace(np.log10(TAU_LONG), 4, 20)
        ax[0, 0].loglog(tt, 0.3 * (tt / TAU_LONG) ** -1.5, "k--", lw=1, label="∝ t^-1.5")
        ax[0, 0].set_xlabel("trapping time τ (outside the core)"); ax[0, 0].set_ylabel("P(τ' > τ)")
        ax[0, 0].set_title("trapping-time survival"); ax[0, 0].legend(fontsize=7)

        ax[0, 1].errorbar(R[:, 0], R[:, 5], yerr=R[:, 11], fmt="o-", capsize=3,
                          label="fraction of orbit time in long traps (τ>%g)" % TAU_LONG)
        ax[0, 1].plot(R[:, 0], R[:, 12], "^-",
                      label=f"chaotic ICs needing >{N_LYAP} Lyapunov times to be detected")
        ax[0, 1].plot(R[:, 0], 1 - R[:, 1], "s--", color="0.5", label="chaotic area fraction")
        ax[0, 1].set_xlabel("E"); ax[0, 1].legend(fontsize=7)
        ax[0, 1].set_title("more chaos, less stickiness?")
        ax[0, 1].annotate("E=0.105: sea is a thin layer,\ncore definition fails", (0.105, 0.0),
                          xytext=(0.108, 0.35), fontsize=7, arrowprops=dict(arrowstyle="->", lw=0.6))

        ax[1, 0].plot(R[:, 0], R[:, 13], "o-")
        ax[1, 0].set_xlabel("E"); ax[1, 0].set_ylabel("median λ of the chaotic sea")
        ax[1, 0].set_title("Lyapunov exponent of the sea (T=3000)")

        ax[1, 1].axvline(N_LYAP, color="k", lw=0.6, ls=":")
        ax[1, 1].set_xlabel("λ_E · t_chaos  (Lyapunov times until SALI < 1e-8)")
        ax[1, 1].set_ylabel("fraction of chaotic ICs not yet detected")
        ax[1, 1].set_title("chaos-detection survival, in Lyapunov times")
        ax[1, 1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(ROOT / "figures" / "stickiness.png", dpi=130)
    az[0].set_ylabel("p_y")
    fz.suptitle(f"Sticky zones: crossings belonging to excursions longer than τ={TAU_LONG:g} "
                "(grey = islands, black line = core boundary)")
    fz.savefig(ROOT / "figures" / "sticky_zones.png", dpi=120, bbox_inches="tight")
    np.savetxt(ROOT / "results" / "stickiness.txt", R, fmt="%.5g",
               header="E regular_frac core_dist mean_tau median_tau sticky_time_frac "
                      "long_per_1e4 median_flight gamma n_tail island_switch_frac sticky_frac_sem "
                      "slow_detect_frac lambda_sea")


if __name__ == "__main__":
    main()

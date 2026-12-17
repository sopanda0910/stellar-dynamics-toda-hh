"""One chaotic HH orbit in the overlap zone of the 1/5 and 1/8 chains, at HH energy E = 0.125 (all numerical).

The orbit starts on p_y = 0 between the 1/8 chain's island centre and the 1/5 chain's X point, where tori separated the
chains at lower energy (y0 = -0.0845, picked from 24 launches at E = 0.120 and 0.125 as one that visits both chains; at
E = 0.120 no launch did so within t = 40000: the remains of the last torus still hold the two regions apart). Panels:
  (a) the section: HH's surviving tori (grey), orbits locked in island chains (orange; from chirikov_sequence.pkl), and the
      chaotic orbit's crossings coloured by its running rotation number;
  (b) running rotation number about the loop orbit (mean angle advance over WIN crossings) against time: it hovers near
      1/5, then near 1/8, and moves between them;
  (c) how much time it spends at each running rotation number;
  (d) divergence of two orbits started 1e-9 apart (phase-space distance, log scale): exponential growth, i.e. chaos;
  (e), (f) the orbit in (x, y) during its longest stay near 1/5 and near 1/8, with the periodic orbit at that chain's
      island centres (results/hh_chain_continuation_1-{5,8}.pkl) for comparison.
Running rho near 0 means the orbit is in the outer chaotic sea round the triple-orbit islands, not circling the loop orbit.
Writes figures/10_torus_mapping/torus_mapping__chaotic_orbit.png.  Usage: .venv/Scripts/python scripts/chaotic_orbit_overlap.py
"""
import pickle
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from todahh import plotstyle as ps  # noqa: E402
from todahh.potentials import phi_hh, force_hh  # noqa: E402
from overlap_vs_chaos import zone_edges, loop_centre, orbit_points  # noqa: E402

E = 0.125
Y0 = -0.0845
T_RUN = 40000.0
WIN = 24                     # crossings per running-rotation-number window (3 x 8)


def rhs(t, w):
    fx, fy = force_hh(w[0], w[1])
    return [w[2], w[3], fx, fy]


def run(y0, t_end, dense=True):
    ev = lambda t, w: w[0]
    ev.direction = 1
    w0 = [0, y0, np.sqrt(2 * (E - phi_hh(0, y0))), 0]
    kw = dict(t_eval=np.arange(0, t_end, 0.1)) if dense else {}
    return solve_ivp(rhs, (0, t_end), w0, method="DOP853", rtol=1e-11, atol=1e-12, events=ev, **kw)


def running_rho(Y, P, yc):
    """Mean angle advance per crossing about the loop orbit, over a sliding window of WIN crossings."""
    d = np.diff(np.unwrap(np.arctan2(P, Y - yc))) / (2 * np.pi)
    return np.abs(np.convolve(d, np.ones(WIN) / WIN, mode="valid"))


def longest_stay(rho, target, tol=0.012):
    """(start, end) indices of the longest run of windows with |rho - target| < tol; None if there is none."""
    ok = np.abs(rho - target) < tol
    best, start = None, None
    for i, v in enumerate(np.r_[ok, False]):
        if v and start is None:
            start = i
        if not v and start is not None:
            if best is None or i - start > best[1] - best[0]:
                best = (start, i)
            start = None
    return best


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ps.use()
    yc = loop_centre(E)
    y8, y5 = zone_edges(E)
    y0 = Y0
    s = run(y0, T_RUN)
    keep = s.t_events[0] > 1e-6
    tc, C = s.t_events[0][keep], s.y_events[0][keep]
    Y, P = C[:, 1], C[:, 3]
    rho = running_rho(Y, P, yc)
    tr = tc[WIN // 2: WIN // 2 + len(rho)]
    # twin orbit, 1e-9 away, for the divergence test
    s2 = run(y0 + 1e-9, 600.0)
    s1 = run(y0, 600.0)
    dist = np.linalg.norm(s1.y - s2.y, axis=0)
    seq = pickle.loads((ROOT / "results" / "chirikov_sequence.pkl").read_bytes())
    bg = min(seq, key=lambda d: abs(d["E"] - E))

    fig = plt.figure(figsize=(19, 10.5), layout="constrained")
    g = fig.add_gridspec(2, 4)
    norm = plt.Normalize(0.10, 0.24)
    cmap = plt.get_cmap("coolwarm_r")
    # (a) section
    a = fig.add_subplot(g[0, 0])
    for o in bg["orbits"]:
        if o["kind"] in ("torus", "other"):
            a.plot(o["y"], o["py"], ".", color="0.75", ms=0.6, rasterized=True)
        elif o["kind"] == "locked":
            a.plot(o["y"], o["py"], ".", color="C1", ms=1.0, rasterized=True)
    sc = a.scatter(Y[WIN // 2: WIN // 2 + len(rho)], P[WIN // 2: WIN // 2 + len(rho)], c=rho, cmap=cmap, norm=norm, s=0.8,
                   rasterized=True)
    a.plot(y0, 0, "k*", ms=12, label="start of the chaotic orbit")
    a.plot([], [], ".", color="0.75", ms=8, label="HH surviving tori")
    a.plot([], [], ".", color="C1", ms=8, label="HH orbits locked in chains")
    a.set(xlabel=ps.SECTION_Y, ylabel=ps.SECTION_PY, xlim=(-0.35, 0.65), ylim=(-0.42, 0.42),
          title=f"(a) One chaotic orbit at HH energy E = {E} (colour: its running ρ)")
    a.legend(fontsize=8, loc="lower left", markerscale=1.2)
    cb = fig.colorbar(sc, ax=a, shrink=0.8)
    cb.set_label("running rotation number ρ")
    # (b) running rho against time
    b = fig.add_subplot(g[0, 1:])
    b.axhspan(0, 0.05, color="0.85", lw=0, label="ρ ≈ 0: in the outer chaotic sea, not circling the loop orbit")
    b.plot(tr, rho, "-", color="k", lw=0.5)
    for v, col, lab in ((0.2, "C0", "1/5"), (0.125, "C3", "1/8")):
        b.axhline(v, color=col, lw=1.5, ls="--", label=f"ρ = {lab}: the {lab} chain")
    i5, i8 = longest_stay(rho, 0.2), longest_stay(rho, 0.125)
    for st, col in ((i5, "C0"), (i8, "C3")):
        if st is not None:
            b.axvspan(tr[st[0]], tr[min(st[1], len(tr) - 1)], color=col, alpha=0.25)
    b.set(xlabel="time (HH units)", ylabel=f"running ρ (mean over {WIN} crossings)", ylim=(0.0, 0.32),
          title="(b) One orbit, trapped for a while near each chain in turn, between them, and in the outer sea "
                "(shaded: its longest stays near 1/5 and near 1/8)")
    b.legend(fontsize=9, loc="upper right", ncol=3)
    # (c) time at each rho
    c = fig.add_subplot(g[1, 0])
    c.hist(rho, bins=np.linspace(0, 0.32, 65), color="0.4", density=True)
    for v, col, ls, lab in ((0.2, "C0", "--", "1/5"), (0.125, "C3", "--", "1/8"), (1 / 6, "0.3", ":", "1/6"),
                            (2 / 13, "0.3", ":", "2/13")):
        c.axvline(v, color=col, ls=ls, lw=1.5)
        c.text(v, 0.97, lab, transform=c.get_xaxis_transform(), ha="center", va="top", fontsize=8.5, color=col,
               bbox=dict(fc="w", ec="none", pad=0.5))
    c.set(xlabel="running ρ", ylabel="fraction of time (density)",
          title="(c) Where it spends its time: the outer sea (ρ ≈ 0),\nthe thin chains between 1/5 and 1/8, and both main chains")
    # (d) divergence
    d = fig.add_subplot(g[1, 1])
    d.semilogy(s1.t, np.maximum(dist, 1e-16), "k-", lw=0.8)
    hi = int(np.argmax(dist > 1e-2))                       # fit from the start to where the separation saturates
    fit = (hi > 10) and np.polyfit(s1.t[:hi], np.log(dist[:hi]), 1)
    if fit is not False:
        d.semilogy(s1.t[:hi], np.exp(np.polyval(fit, s1.t[:hi])), "r--", lw=1.5,
                   label=f"mean exponential growth, rate ≈ {fit[0]:.3f} per time unit")
        d.legend(fontsize=9)
    d.set(xlabel="time (HH units)", ylabel="distance between two orbits started 1e-9 apart",
          title="(d) Nearby orbits separate exponentially: chaotic")
    # (e), (f) xy of the longest stays near each chain, each with the periodic orbit at that chain's island centres
    xx, yy = np.meshgrid(np.linspace(-1, 1, 300), np.linspace(-1, 1, 300))
    for col_i, (st, col, q, ch) in enumerate(((i5, "C0", 5, "1-5"), (i8, "C3", 8, "1-8"))):
        e = fig.add_subplot(g[1, 2 + col_i])
        e.contour(xx, yy, phi_hh(xx, yy), levels=[E], colors="k", linewidths=0.8)
        R = pickle.loads((ROOT / "results" / f"hh_chain_continuation_{ch}.pkl").read_bytes())["elliptic"]
        Ek = min(R, key=lambda x: abs(x - E))
        z, T = R[Ek]["z"], R[Ek]["T"]
        po = solve_ivp(rhs, (0, T), [0, z[0], np.sqrt(2 * (E - phi_hh(0, z[0])) - z[1] ** 2), z[1]], method="DOP853",
                       rtol=1e-11, atol=1e-12, t_eval=np.linspace(0, T, 3000))
        if st is not None:
            t0, t1 = tr[st[0]], tr[min(st[1], len(tr) - 1)]
            m = (s.t >= t0) & (s.t <= min(t1, t0 + 300))
            e.plot(s.y[0, m], s.y[1, m], "-", color=col, lw=0.4, alpha=0.8,
                   label=f"chaotic orbit while ρ ≈ 1/{q}\n(t = {t0:.0f}–{min(t1, t0 + 300):.0f})")
        e.plot(po.y[0], po.y[1], "k-", lw=1.6, label=f"periodic orbit at the 1/{q}\nchain's island centres")
        e.set(xlabel="x", ylabel="y", aspect="equal", xlim=(-0.65, 0.65), ylim=(-0.5, 0.95),
              title=f"({'ef'[col_i]}) Near the 1/{q} chain it takes that chain's shape")
        e.legend(fontsize=8, loc="upper center")
    fig.suptitle("A chaotic orbit in the overlap zone of the 1/5 and 1/8 chains, HH energy E = 0.125 (numerical; "
                 "section x = 0, p_x > 0)", fontsize=12.5)
    fig.savefig(ps.figpath("torus_mapping__chaotic_orbit.png"))
    dur = lambda st: "none" if st is None else f"{tr[min(st[1], len(tr) - 1)] - tr[st[0]]:.0f}"
    print(f"start y0 = {y0:.4f} (zone {y8:.4f} .. {y5:.4f}); crossings {len(Y)}; longest stays: 1/5 {dur(i5)}, 1/8 {dur(i8)}"
          f"; time fractions near 1/5 {np.mean(np.abs(rho - 0.2) < 0.012):.2f}, near 1/8 {np.mean(np.abs(rho - 0.125) < 0.012):.2f},"
          f" outer sea {np.mean(rho < 0.05):.2f}")


if __name__ == "__main__":
    main()

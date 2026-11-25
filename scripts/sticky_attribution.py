"""Loose end from the stickiness study: why do the stickiness measures rise
again at E = 0.163?

Original hypothesis (rejected): the stable triple-orbit family's stability
changes near E = 0.153-0.166 create sticky islands around the triple orbit.

Test: attribute every long trapping episode (tau > TAU_LONG, as in
scripts/stickiness.py) to the island it spends most crossings next to, and
classify islands by the periodic orbit they belong to (classify_islands):
the loop orbit (section point y > 0), its time-reversed partner (the y < 0
'crescent'), the stable triple orbit, or other. After the loop orbits
period-double (R = 1 at E ~ 0.147) their islands become period-2 pairs, which
are attributed to the parent loop orbit by following the section map.
Report the sticky time per class.

Writes results/sticky_attribution.txt, figures/sticky_attribution.png
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from todahh.sea import load, SeaGeometry  # noqa: E402
from todahh import plotstyle as ps  # noqa: E402
from stickiness import excursions, TAU_LONG, CORE_Q  # noqa: E402

ENERGIES = [0.125, 0.135, 0.145, 0.155, 0.163]
CLASSES = ["loop", "partner loop", "stable triple", "other"]


def partner_loop_point(E, yl):
    """Section point of the time-reversed loop orbit. The loop orbit through
    (0, yl) with p_x > 0 next crosses x = 0 with p_x < 0 at (0, y2), p_y = 0;
    its time reverse (the opposite-sense loop) crosses there with p_x > 0."""
    from scipy.integrate import solve_ivp
    from todahh.potentials import phi_hh, force_hh, make_rhs
    w0 = [0.0, yl, np.sqrt(2 * (E - phi_hh(0.0, yl))), 0.0]
    ev = lambda t, w: w[0]
    ev.direction, ev.terminal = -1, True
    r = solve_ivp(make_rhs(force_hh), (0, 20), w0, events=ev, rtol=1e-10, atol=1e-12, first_step=1e-3)
    return float(r.y_events[0][0][1])


def chain_members(geo, E, k, n_map=4):
    """Islands visited by the section map from island k's centre (an island chain)."""
    from todahh import fastint
    y, p = geo.island_centres()[k - 1][:2]
    w = np.array([[0.0, y, np.sqrt(max(2 * (E - phi_hh0(y)) - p * p, 0.0)), p]])
    r = fastint.run(w, 8.0 * n_map, pot="hh", tangent=False, record_sos=True)
    _, t, ys, pys = r["sos"]
    o = np.argsort(t)
    i, j = geo.pixel(ys[o][:n_map], pys[o][:n_map])
    return {k} | {int(q) for q in geo.islands[i, j] if q}


def phi_hh0(y):
    from todahh.potentials import phi_hh
    return phi_hh(0.0, y)


def classify_islands(geo, E, fam, tol=0.06):
    """Island label -> class.

    'loop'          : contains the loop orbit's section point (y_loop, 0), y_loop > 0,
                      or is part of an island chain (islands mapped into each other by
                      the section map) centred on that point: after the loop orbit
                      period-doubles (R = 1 at E ~ 0.147) its island is replaced by a
                      pair of period-2 islands on either side of it.
    'partner loop'  : the same for the time-reversed loop orbit, whose section point
                      (y2, 0) has y2 < 0 (the 'crescent' island).
    'stable triple' : contains (0, +-p_t).
    'other'         : everything else (higher-period chains, satellites)."""
    loop = fam[fam[:, 0] == 0]; tri = fam[fam[:, 0] == 2]
    yl = np.interp(E, loop[:, 1], loop[:, 2])
    y2 = partner_loop_point(E, yl)
    pt = abs(np.interp(E, tri[:, 1], tri[:, 3]))
    out = {k: "other" for k in range(1, geo.n_islands + 1)}
    for (y, p), c in [((yl, 0.0), "loop"), ((y2, 0.0), "partner loop"),
                      ((0.0, pt), "stable triple"), ((0.0, -pt), "stable triple")]:
        i, j = geo.pixel(np.array([y]), np.array([p]))
        lab = geo.islands[i[0], j[0]]
        if lab:
            out[lab] = c
    # period-2 chains around an unstable loop orbit
    cen = geo.island_centres()
    sizes = geo.island_sizes()
    for k in range(1, geo.n_islands + 1):
        if out[k] != "other" or sizes[k - 1] < 10:
            continue
        mem = sorted(chain_members(geo, E, k))
        if len(mem) < 2:
            continue
        c = cen[np.array(mem) - 1, :2].mean(0)
        if np.hypot(c[0] - yl, c[1]) < tol:
            for m in mem:
                out[m] = "loop"
    # the time-reversed loop's islands are the time-reversal images of the loop's:
    # a point (y, p_y) in a loop island next crosses x = 0 with p_x < 0 at (y', p_y');
    # the reversed orbit crosses x = 0 with p_x > 0 at (y', -p_y')
    for k in [k for k, c in out.items() if c == "loop"]:
        y, p = cen[k - 1][:2]
        y_, p_ = reverse_image(E, y, p)
        i, j = geo.pixel(np.array([y_]), np.array([p_]))
        lab = geo.islands[i[0], j[0]]
        if lab and out[lab] == "other":
            out[lab] = "partner loop"
    return out, yl, y2


def reverse_image(E, y, p):
    """Section point (p_x > 0) of the time reverse of the orbit through (0, y, p_x > 0, p)."""
    from scipy.integrate import solve_ivp
    from todahh.potentials import force_hh, make_rhs
    w0 = [0.0, y, np.sqrt(max(2 * (E - phi_hh0(y)) - p * p, 0.0)), p]
    ev = lambda t, w: w[0]
    ev.direction, ev.terminal = -1, True
    r = solve_ivp(make_rhs(force_hh), (0, 20), w0, events=ev, rtol=1e-10, atol=1e-12, first_step=1e-3)
    _, y_, _, p_ = r.y_events[0][0]
    return float(y_), -float(p_)


CLASS_COLOUR = {"loop": "C0", "partner loop": "C9", "stable triple": "C3", "other": "C2"}
CLASS_SHORT = {"loop": "loop-orbit island(s)", "partner loop": "time-reversed loop (crescent)",
               "stable triple": "stable-triple islands", "other": "other islands"}
CLASS_LABEL = {"loop": "loop-orbit island: contains the loop orbit's section point\n(y_loop, 0), y_loop > 0, or the period-2 island pair\naround it once the loop orbit has period-doubled",
               "partner loop": "time-reversed loop orbit's island (the y < 0 'crescent'),\nor its period-2 island pair",
               "stable triple": "stable-triple island (contains (0, ±p_t))",
               "other": "other islands (satellites, higher-period chains)"}


def analyse(E, fam):
    """Sticky time and island area per island class, for one energy."""
    d, cm = load(E)
    geo = SeaGeometry(cm, d["component"])
    thr = np.quantile(geo.dist[geo.comp], CORE_Q)
    core = geo.comp & (geo.dist >= thr)
    ex = [e for e in excursions(d, geo, core) if e[2] - e[1] > TAU_LONG]
    T_total = d["T"] * len(np.unique(d["i"]))
    sizes = geo.island_sizes()
    cls, yl, y2 = classify_islands(geo, E, fam)
    t_cls = {k: 0.0 for k in CLASSES}
    a_cls = {k: 0.0 for k in CLASSES}
    for k in range(geo.n_islands):
        a_cls[cls[k + 1]] += sizes[k] / geo.mask.sum()
    for e in ex:
        t_cls[cls.get(e[3], "other")] += (e[2] - e[1]) / T_total
    row = (E, *[t_cls[k] for k in CLASSES], *[a_cls[k] for k in CLASSES])
    print(f"E={E}: sticky time fraction by island class " +
          ", ".join(f"{k}: {t_cls[k]:.3f}" for k in CLASSES) +
          " | island area fraction " + ", ".join(f"{k}: {a_cls[k]:.3f}" for k in CLASSES), flush=True)
    seg = np.concatenate([e[4] for e in ex]) if ex else np.array([], int)
    return dict(E=E, row=row, geo=geo, cls=cls, y_long=d["y"][seg], py_long=d["py"][seg], y_loop=yl, y_partner=y2)


def plot(res, R):
    """figures/sticky_attribution.png: island classes per E + sticky time per class vs E."""
    ps.use()
    n = len(res)
    fig = plt.figure(figsize=(17, 9.2), layout="constrained")
    gs = fig.add_gridspec(2, 4)
    axs = [fig.add_subplot(gs[i // 3, i % 3]) for i in range(n)]
    for a, r in zip(axs, res):
        geo = r["geo"]
        img = np.full(geo.shape + (3,), 1.0)
        img[geo.mask & geo.comp] = 0.93
        for k in range(geo.n_islands):
            img[geo.islands == k + 1] = matplotlib.colors.to_rgb(CLASS_COLOUR[r["cls"][k + 1]])
        a.imshow(img, origin="lower", aspect="auto", interpolation="nearest",
                 extent=[geo.Y.min(), geo.Y.max(), geo.PY.min(), geo.PY.max()])
        a.plot(r["y_long"], r["py_long"], ",", color="k", alpha=0.15, rasterized=True)
        a.plot(r["y_loop"], 0.0, "x", color="m", ms=7, mew=1.6)
        a.set_title(f"E = {r['E']}")
        a.set_xlabel(ps.SECTION_Y)
        a.set_ylabel(ps.SECTION_PY)
        a.grid(False)
    for a, r in zip(axs, res):
        a.plot(r["y_partner"], 0.0, "+", color="m", ms=9, mew=1.6)
        if r["E"] > 0.148:
            a.text(0.02, 0.02, "both loop orbits have period-doubled (R = 1 at E = 0.147):\n"
                   "their islands are now pairs of period-2 islands", transform=a.transAxes,
                   fontsize=7.5, bbox=dict(fc="white", ec="0.6", alpha=0.9))
    # legend slot
    leg = fig.add_subplot(gs[1, 2])
    leg.axis("off")
    handles = [Patch(color=CLASS_COLOUR[k], label=CLASS_LABEL[k]) for k in CLASSES]
    handles += [Patch(color="0.93", label="main chaotic sea"),
                Line2D([], [], ls="", marker="s", ms=4, color="k", alpha=0.5,
                       label=f"section crossings during long traps (τ > {TAU_LONG:g});\n"
                             "each trap is assigned to the island it spends\n"
                             "most crossings next to"),
                Line2D([], [], ls="", marker="x", color="m", mew=1.6,
                       label="loop periodic orbit's section point (y_loop, 0)"),
                Line2D([], [], ls="", marker="+", color="m", mew=1.6, ms=9,
                       label="time-reversed loop orbit's section point (y2, 0)")]
    leg.legend(handles=handles, loc="center left", fontsize=8.5, frameon=False)

    b = fig.add_subplot(gs[:, 3])
    for j, k in enumerate(CLASSES):
        b.plot(R[:, 0], R[:, 1 + j], "o-", color=CLASS_COLOUR[k], label=CLASS_SHORT[k])
    b.plot(R[:, 0], R[:, 1:1 + len(CLASSES)].sum(1), "k--", marker=".", label="all islands (total sticky fraction)")
    b.set_xticks(R[:, 0])
    b.set_xlabel("energy E")
    b.set_ylabel("fraction of total orbit time spent in long traps (τ > 300)")
    b.set_title("Sticky time split by island class\n(16 orbits: uncertainty ≈ ±0.02)")
    b.legend(fontsize=8, loc="upper left")
    b.set_ylim(-0.005, 0.2)
    fig.suptitle("Why does stickiness rise again at E = 0.163?  "
                 "Long traps attributed to the islands they hug", fontsize=12)
    fig.savefig(ROOT / "figures" / "sticky_attribution.png", dpi=120, bbox_inches="tight")
    plt.close(fig)


def main():
    fam = np.loadtxt(ROOT / "results" / "periodic_families_hh.txt")
    res = [analyse(E, fam) for E in ENERGIES]
    R = np.array([r["row"] for r in res])
    np.savetxt(ROOT / "results" / "sticky_attribution.txt", R, fmt="%.5f",
               header="E sticky_loop sticky_partner_loop sticky_triple sticky_other area_loop area_partner_loop area_triple area_other")
    plot(res, R)


if __name__ == "__main__":
    main()

"""What the orbits of HH's prominent island chains look like, at HH energy E = 0.105 (all numerical, no theory).

For each chain (loop side 1/5, 1/8, 2/13; inside the triple-orbit island 1/6):
  * the stable and unstable q-periodic orbits from results/chain_barrier.txt (Newton-converged by chain_barrier.py);
  * an orbit trapped in the chain: launched a quarter of the way from a stable point towards the nearest unstable
    point, so it librates round the island centres instead of circulating round the loop orbit.
Three panels per chain:
  (a) the section x = 0, p_x > 0: HH orbits for context (grey), the chain's stable (o) and unstable (x) points, and the
      trapped orbit's crossings (coloured), which ring the q islands;
  (b) the stable periodic orbit in the (x, y) plane, coloured by time over one period, with its q upward crossings of
      x = 0 marked; the unstable periodic orbit dashed;
  (c) the trapped orbit in (x, y): a thickened version of (b).
Writes figures/01_hh_phase_space/chain_orbits__{loop,more}.png (loop: 1/5 and 1/8; more: 2/13 and 1/6).
Usage: .venv/Scripts/python scripts/chain_orbits.py        (about a minute)
"""
import re
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh import fastint, plotstyle as ps  # noqa: E402
from todahh.potentials import phi_hh, force_hh  # noqa: E402

E = 0.105
# (name in chain_barrier.txt, side, q, where the chain lives)
CHAINS = [("1/5", 0, 5, "loop side: 5 islands round the loop orbit"),
          ("1/8", 0, 8, "loop side: 8 islands round the loop orbit"),
          ("2/13", 0, 13, "loop side: 13 islands, between 1/5 and 1/8"),
          ("1/6", 1, 6, "inside the triple-orbit island: 6 islands round the stable triple orbit")]


def rhs(t, w):
    fx, fy = force_hh(w[0], w[1])
    return [w[2], w[3], fx, fy]


def launch(y, py):
    """Phase-space point on the section x = 0, p_x > 0 at energy E."""
    return [0.0, y, np.sqrt(2 * (E - phi_hh(0, y)) - py * py), py]


def integrate(z0, t_end, n_out=4000):
    """Orbit from section point z0 = (y, p_y): dense samples of (x, y), and its upward crossings of x = 0."""
    ev = lambda t, w: w[0]
    ev.direction = 1
    s = solve_ivp(rhs, (0, t_end), launch(*z0), method="DOP853", rtol=1e-11, atol=1e-12, events=ev,
                  t_eval=np.linspace(0, t_end, n_out))
    keep = s.t_events[0] > 1e-6                       # the launch itself is not a crossing
    return s.t, s.y, s.y_events[0][keep][:, [1, 3]]


def periodic_orbits(name, side):
    """(y, p_y) and period T of the chain's stable and unstable periodic orbits, from chain_barrier.txt."""
    txt = (ROOT / "results" / "chain_barrier.txt").read_text()
    blk = txt.split(f"== E={E} chain {name} side {side}")[1].split("==")[0]
    out = {}
    for kind in ("elliptic", "hyperbolic"):
        m = re.search(kind + r"\s+\(([-\d.]+), ([-\d.]+)\).*?T ([\d.]+)", blk)
        out[kind] = (np.array([float(m.group(1)), float(m.group(2))]), float(m.group(3)))
    return out


def background():
    """Section of 70 HH orbits launched along p_y = 0, for context."""
    lo, hi = (brentq(lambda y: phi_hh(0, y) - E, a, b) for a, b in ((-1, 0), (0, 1)))
    ys = np.linspace(lo, hi, 72)[1:-1]
    k, t, y, py = fastint.run(np.array([launch(y, 0.0) for y in ys]), 2000.0, pot="hh", tangent=False,
                              record_sos=True)["sos"]
    yb = np.linspace(lo, hi, 400)
    pb = np.sqrt(np.maximum(2 * (E - phi_hh(0 * yb, yb)), 0))
    return (y, py), (np.r_[yb, yb[::-1]], np.r_[pb, -pb[::-1]])


def draw(chains, fname, bg):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    ps.use()
    (by, bpy), (ey, epy) = bg
    gx = np.linspace(-1, 1, 400)
    X, Y = np.meshgrid(gx, gx)
    fig, ax = plt.subplots(len(chains), 3, figsize=(15, 4.9 * len(chains)), layout="constrained")
    for row, (name, side, q, where) in zip(ax, chains):
        po = periodic_orbits(name, side)
        (ze, Te), (zh, Th) = po["elliptic"], po["hyperbolic"]
        # one period (slightly more, so the return to the start is caught as the q-th crossing)
        te, we, se = integrate(ze, Te * 1.002); se = se[:q]
        th, wh, sh = integrate(zh, Th * 1.002); sh = sh[:q]
        # trapped orbit: a quarter of the way from the stable point to the nearest unstable point
        zn = sh[np.argmin(np.hypot(*(sh - ze).T))]
        tt, wt, st = integrate(ze + 0.25 * (zn - ze), 25 * Te, n_out=20000)
        # (a) section
        a = row[0]
        a.plot(by, bpy, ".", color="0.75", ms=0.8, rasterized=True)
        a.plot(ey, epy, "k-", lw=0.8)
        a.plot(*st.T, ".", color="C2", ms=2.5, label="orbit trapped in the chain")
        a.plot(*se.T, "o", color="C0", mec="k", ms=7, label=f"stable {q}-periodic orbit (island centres)")
        a.plot(*sh.T, "x", color="C3", ms=8, mew=2, label=f"unstable {q}-periodic orbit (X points)")
        a.set(xlabel=ps.SECTION_Y, ylabel=ps.SECTION_PY, title=f"{name} chain, HH energy E = {E}: section\n({where})")
        a.legend(fontsize=8, loc="lower left", markerscale=1.5)
        # (b) periodic orbits in (x, y), stable one coloured by time
        b = row[1]
        b.contour(X, Y, phi_hh(X, Y), levels=[E], colors="k", linewidths=0.8)
        b.plot(wh[0], wh[1], "--", color="C3", lw=0.9, label="unstable periodic orbit")
        seg = np.stack([we[:2, :-1].T, we[:2, 1:].T], axis=1)
        lc = LineCollection(seg, cmap="viridis", lw=1.6)
        lc.set_array(te[:-1] / Te)
        b.add_collection(lc)
        b.plot(np.zeros(q), se[:, 0], "o", color="C0", mec="k", ms=6, label=f"its {q} crossings of x = 0, p_x > 0")
        b.axvline(0, color="0.6", lw=0.6, ls=":")
        b.set(xlabel="x", ylabel="y", aspect="equal", xlim=(-0.6, 0.6), ylim=(-0.5, 0.85),
              title=f"stable periodic orbit in the (x, y) plane\n(colour: time / period T = {Te:.1f}; dashed: unstable orbit)")
        b.legend(fontsize=8, loc="upper right")
        cb = fig.colorbar(lc, ax=b, shrink=0.75)
        cb.set_label("time / period")
        # (c) trapped orbit in (x, y)
        c = row[2]
        c.contour(X, Y, phi_hh(X, Y), levels=[E], colors="k", linewidths=0.8)
        c.plot(wt[0], wt[1], "-", color="C2", lw=0.3)
        c.set(xlabel="x", ylabel="y", aspect="equal", xlim=(-0.6, 0.6), ylim=(-0.5, 0.85),
              title=f"orbit trapped in the {name} chain, (x, y), over {25 * Te:.0f} time units\n"
                    f"(a thickened copy of the stable orbit)")
    fig.suptitle("Orbits of HH's island chains (numerical; black: zero-velocity curve Φ_HH = E; "
                 "section x = 0, p_x > 0)", fontsize=12)
    fig.savefig(ps.figpath(fname))


def main():
    bg = background()
    draw(CHAINS[:2], "chain_orbits__loop.png", bg)
    draw(CHAINS[2:], "chain_orbits__more.png", bg)


if __name__ == "__main__":
    main()

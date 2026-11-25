"""Phase 3, last step of toda.pdf: compare the predicted trapped islands with
the HH surface of section.

Resonance studied first: K = (0, 3), the 1:1 resonance at I = 0 that turns
Toda's fully resonant torus into HH's stable/unstable 'triple' orbits.

Measured (HH): the island is bounded by the separatrix of the unstable
triple fixed point X = (y_X, 0). Its unstable manifold is traced by
launching points along the unstable eigenvector of the return map and
following them through the section; where it crosses the line y = 0 through
the stable island centre (0, p_c) gives the island's inner and outer edge
p_in < p_c < p_out.

Predicted (Toda + first-order perturbation theory, scripts/resonances.py):
pendulum half-width dp in the resonant action -> half-width in Henon's I,
dI = |K . Omega^I| dp, around I_r. The island edges along the line are the
HH points (x=0, y=0, p_y) at energy E where I = I_r +- dI. The predicted
X point is Toda's I = 0 point on the line p_y = 0 (zeroth order).

Writes results/islands_compare.txt, results/islands_compare_manifolds.npz,
figures/islands_compare.png

Usage: python scripts/islands_compare.py         (measure + predict + plot, single core)
       python scripts/islands_compare.py --plot  (redraw from the saved results)
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from todahh.potentials import phi_hh, phi_toda, henon_integral  # noqa: E402
from todahh.periodic import find_periodic, jacobian  # noqa: E402
from todahh import fastint  # noqa: E402
from todahh.toda_torus import TodaTorus, section_point  # noqa: E402
from resonances import ENERGIES, line_I, loop_centres  # noqa: E402
from todahh import plotstyle as ps  # noqa: E402


def hh_point(E, y, py):
    ke = 2 * (E - phi_hh(0.0, y)) - py * py
    return np.array([0.0, y, np.sqrt(ke), py]) if ke > 0 else None


def I_on_line(E, py):
    """Henon's I at the HH point (0, 0, p_y) of energy E."""
    return float(henon_integral(hh_point(E, 0.0, py)))


def x_point(E):
    # seed from the Phase 1 table of the unstable triple family (family 1)
    tab = np.loadtxt(ROOT / "results" / "periodic_families_hh.txt")
    fam = tab[tab[:, 0] == 1]
    y0 = np.interp(E, fam[:, 1], fam[:, 2]) if E >= fam[0, 1] else fam[0, 2] * np.sqrt(E / fam[0, 1])
    po = find_periodic(np.array([y0, 0.0]), E, "hh", 1)
    if po is None or po.stable:
        raise RuntimeError(f"no unstable triple orbit at E={E}")
    return po


def manifold_crossings(E, po, n_seed=600):
    """Unstable manifold of the X point. Seeds fill one fundamental domain
    along the unstable eigenvector, so the k-th iterates of consecutive seeds
    are neighbours along the manifold: returns (points, curves) where curves
    is a list of (n_seed, 2) polylines, one per iterate and branch."""
    M = jacobian(po.z, E, "hh", 1)
    ev, V = np.linalg.eig(M)
    k = np.argmax(np.abs(ev))
    lam, v = abs(ev[k].real), np.real(V[:, k])
    v /= np.linalg.norm(v)
    # enough returns to grow 1e-6 to O(0.1), plus a few turns round the island
    n_iter = int(np.ceil(np.log(1e5) / np.log(lam))) + 12
    t_run = 6.6 * n_iter
    pts, curves = [], []
    for sgn in (1, -1):
        d = 1e-6 * lam ** np.linspace(0, 1, n_seed)
        Z = po.z[None, :] + sgn * d[:, None] * v[None, :]
        w0 = np.array([hh_point(E, y, py) for y, py in Z])
        r = fastint.run(w0, t_run, pot="hh", tangent=False, record_sos=True)
        idx, t, y, py = r["sos"]
        order = np.lexsort((t, idx))
        idx, y, py = idx[order], y[order], py[order]
        counts = np.bincount(idx, minlength=n_seed)
        n_common = counts.min()
        start = np.r_[0, np.cumsum(counts)[:-1]]
        for it in range(n_common):
            curves.append(np.column_stack([y[start + it], py[start + it]]))
        pts.append(np.column_stack([y, py]))
    return np.vstack(pts), curves, lam


def measured_edges(E, curves, pc):
    """Inner/outer island edge on the line y = 0: crossings of y = 0 by the
    manifold polylines, nearest to the centre p_c from below and above."""
    cross = []
    for c in curves:
        s = np.sign(c[:, 0])
        for i in np.nonzero(s[:-1] * s[1:] < 0)[0]:
            seg = np.linalg.norm(c[i + 1] - c[i])
            if seg > 0.05:            # consecutive seeds far apart: not a resolved piece
                continue
            f = c[i, 0] / (c[i, 0] - c[i + 1, 0])
            cross.append(c[i, 1] + f * (c[i + 1, 1] - c[i, 1]))
    cross = np.array(cross)
    # reversibility: (y, p_y) -> (y, -p_y) maps the unstable manifold onto the
    # stable one, which bounds the island on the other side
    cross = np.concatenate([cross, -cross])
    up = cross[cross > 0] if len(cross) else cross
    inner, outer = up[up < pc], up[up > pc]
    return (inner.max() if len(inner) else np.nan, outer.min() if len(outer) else np.nan)


def predicted_edges(E, d):
    K = np.array([0, 3])
    sel = np.nonzero((d["res_k"] == K).all(1))[0]
    if not len(sel):
        return None
    i = sel[0]
    ET, Ir, dp = float(d["res_ET"][i]), float(d["res_I"][i]), float(d["res_dp"][i])
    # Omega^I at the resonant torus
    ya, yb, Imax = loop_centres(ET)
    y = brentq(lambda yy: line_I(ET, yy) - Ir, ya, yb, xtol=1e-14)
    T = TodaTorus(section_point(ET, y, 0.0))
    # orient the basis like the resonance file (continued from the cw end) via the slow frequency
    dI = abs(K @ T.OmegaI) * dp
    if abs(T.Omega[1]) > 1e-3:
        pass
    pmax = np.sqrt(2 * E) * 0.999
    pc = np.sqrt(2 * E) / 2
    f = lambda py, target: I_on_line(E, py) - target
    # along y=0, I falls through 0 at p_c and returns to 0 at p_max: bracket
    # each edge on its own side of p_c (above p_c, up to the minimum of I)
    pg = np.linspace(pc, pmax, 400)
    p_min = pg[np.argmin([I_on_line(E, p) for p in pg])]
    edges = []
    for target, (a, b) in ((Ir + dI, (0.02 * pmax, pc)), (Ir - dI, (pc, p_min))):
        try:
            edges.append(brentq(f, a, b, args=(target,)))
        except ValueError:
            edges.append(np.nan)
    # predicted X point: Toda I = 0 point on p_y = 0, y < 0, at the resonant E_T
    yX = brentq(lambda yy: line_I(ET, yy) - Ir, ya, 0.0)
    return dict(pc=pc, edges=sorted(edges), dI=dI, dp=dp, hK=float(d["res_hK"][i]),
                G=float(d["res_G"][i]), yX=yX, ET=ET)


MANIFOLDS = ROOT / "results" / "islands_compare_manifolds.npz"
HEADER = "E p_centre p_in_meas p_out_meas p_in_pred p_out_pred yX_HH yX_pred |h_K| G dp"


def compute():
    """Measure and predict the island at every E; save the table and the
    manifold points (so the figure can be redrawn without integrating)."""
    rows, store = [], {}
    for c, E in enumerate(ENERGIES):
        d = np.load(ROOT / "results" / f"resonances_E{E:.5f}.npz")
        pr = predicted_edges(E, d)
        po = x_point(E)
        pts, curves, lam = manifold_crossings(E, po)
        pc = np.sqrt(2 * E) / 2
        p_in, p_out = measured_edges(E, curves, pc)
        rows.append((E, pc, p_in, p_out, *pr["edges"], po.z[0], pr["yX"], pr["hK"], pr["G"], pr["dp"]))
        store[f"pts_{c}"] = pts.astype(np.float32)
        store[f"lam_{c}"] = lam
        print(f"E={E:.4f}: island on y=0:  measured [{p_in:.4f}, {p_out:.4f}] (width {p_out - p_in:.4f})"
              f"  predicted [{pr['edges'][0]:.4f}, {pr['edges'][1]:.4f}] "
              f"(width {pr['edges'][1] - pr['edges'][0]:.4f});  X point y: HH {po.z[0]:.4f}, "
              f"Toda-predicted {pr['yX']:.4f};  multiplier lambda = {lam:.3f}", flush=True)
    R = np.array(rows)
    np.savetxt(ROOT / "results" / "islands_compare.txt", R, fmt="%.6g", header=HEADER)
    np.savez_compressed(MANIFOLDS, E=np.array(ENERGIES), **store)
    return R


def plot():
    """Figure from results/islands_compare.txt + islands_compare_manifolds.npz."""
    ps.use()
    R = np.loadtxt(ROOT / "results" / "islands_compare.txt")
    M = np.load(MANIFOLDS)
    fig = plt.figure(figsize=(17, 9.6), layout="constrained")
    gs = fig.add_gridspec(2, 4, width_ratios=[1, 1, 1, 1.15])
    secs = [fig.add_subplot(gs[r, c]) for r in range(2) for c in range(3)]
    for c, (a, row) in enumerate(zip(secs, R)):
        E, pc, p_in, p_out, q_in, q_out, yX, yXp = row[:8]
        pts = M[f"pts_{c}"]
        # energy boundary of the HH section: p_y^2 = 2 (E - Phi_HH(0, y))
        yy = np.linspace(-0.8, 0.9, 20001)
        k = 2 * (E - phi_hh(0.0, yy))
        ok = k > 0
        yb, pb = yy[ok], np.sqrt(k[ok])
        a.plot(np.r_[yb, yb[::-1], yb[:1]], np.r_[pb, -pb[::-1], pb[:1]], color="0.5", lw=0.8)
        # unstable manifold, and its mirror p_y -> -p_y = the stable manifold
        a.plot(pts[:, 0], -pts[:, 1], ".", ms=0.6, color="#9ecae1", rasterized=True)
        a.plot(pts[:, 0], pts[:, 1], ".", ms=0.6, color="0.15", rasterized=True)
        a.axvline(0, color="0.6", lw=0.6, ls="--")
        a.plot([0, 0], [p_in, p_out], "o", ms=7, mfc="none", mec="C0", mew=1.6)
        a.plot([0, 0], [q_in, q_out], "x", ms=8, mew=2, color="C3")
        a.plot(yX, 0, "o", ms=7, color="C0", mec="k")
        a.plot(yXp, 0, "P", ms=8, color="C3", mec="k", mew=0.6)
        a.plot(0, pc, "*", ms=10, color="C2", mec="k", mew=0.5)
        a.set_title(f"E = {E:.4f}:  HH width {p_out - p_in:.3f}, predicted {q_out - q_in:.3f}")
        a.set_xlabel("y   (section x = 0, p_x > 0)")
        a.set_ylabel("p_y")
        a.set_aspect("equal", adjustable="datalim")
    handles = [
        plt.Line2D([], [], ls="none", marker=".", ms=8, color="0.15",
                   label="unstable manifold of the HH X point (computed)"),
        plt.Line2D([], [], ls="none", marker=".", ms=8, color="#9ecae1",
                   label="stable manifold = its mirror p_y → −p_y (reversibility)"),
        plt.Line2D([], [], color="0.5", lw=0.8, label="edge of the energy surface (p_x = 0)"),
        plt.Line2D([], [], ls="none", marker="o", ms=7, color="C0", mec="k",
                   label="HH X point: unstable triple orbit"),
        plt.Line2D([], [], ls="none", marker="o", ms=7, mfc="none", mec="C0", mew=1.6,
                   label="HH island edges on y = 0 (first manifold crossings)"),
        plt.Line2D([], [], ls="none", marker="*", ms=10, color="C2", mec="k",
                   label="island centre: stable triple orbit, p_y = √(2E)/2"),
        plt.Line2D([], [], ls="none", marker="P", ms=8, color="C3", mec="k",
                   label="Toda prediction of the X point (I = 0 on p_y = 0, zeroth order)"),
        plt.Line2D([], [], ls="none", marker="x", ms=8, mew=2, color="C3",
                   label="Toda + pendulum island edges on y = 0 (maximum width)"),
    ]
    b = fig.add_subplot(gs[0, 3])
    b.plot(R[:, 0], R[:, 3] - R[:, 2], "o-", color="k", label="HH measured (separatrix)")
    b.plot(R[:, 0], R[:, 5] - R[:, 4], "x--", color="C3", mew=2, ms=8,
           label="Toda + pendulum, maximum width")
    b.axvline(0.135, color="0.6", ls=":", lw=1)
    b.text(0.1345, 0.085, "stable triple orbit\nturns unstable", ha="right", fontsize=8, color="0.35")
    b.set(xlabel="energy E", ylabel="island width on the line y = 0  (Δp_y = p_out − p_in)",
          title="Width of the (0,3) island vs E")
    b.legend(loc="upper left", fontsize=8)
    leg = fig.add_subplot(gs[1, 3])
    leg.axis("off")
    leg.legend(handles=handles, loc="upper left", fontsize=8.5, title="symbols in the section panels",
               title_fontsize=9, frameon=True)
    leg.text(0.0, 0.33,
             "The island around the stable triple orbit is bounded by the\n"
             "separatrix: the stable/unstable manifolds of the X point.\n"
             "Its width is read off where they cut the line y = 0 nearest\n"
             "to the centre. Prediction: pendulum half-width Δp in the\n"
             "resonant action, converted to Hénon's I by ΔI = |K·Ω^I| Δp\n"
             "and mapped to p_y on y = 0. 'Maximum width' ignores the\n"
             "resonance phase (see islands_phase.png for the full pendulum).",
             transform=leg.transAxes, va="top", fontsize=8.5, color="0.2")
    fig.suptitle("Does first-order Toda perturbation theory predict the HH triple-orbit island "
                 "(resonance K = (0,3))?  Toda prediction (red) vs HH measurement (blue)", fontsize=12)
    fig.savefig(ROOT / "figures" / "islands_compare.png")


def main():
    if "--plot" not in sys.argv:
        compute()
    plot()


if __name__ == "__main__":
    main()

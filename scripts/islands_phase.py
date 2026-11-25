"""Phase 3, refinement of the island comparison: use the full pendulum,
including the resonance phase, point by point along the line y = 0.

For each HH point z = (0, 0, p_x, p_y) at energy E, take the Toda torus
through z itself (so its angles are zero at z). Then the resonant term of
Delta at z is 2 Re h_K (with h_K of that torus) and the pendulum energy is
    H_pend(z) = G p^2 / 2 + 2 Re h_K,     p = (I(z) - I_r) / (K . Omega^I).
The separatrix passes through the unstable point, where the potential is at
its maximum +2|h_K| (G > 0), so z is inside the island iff H_pend < 2|h_K|.
The island centre (stable triple orbit, p_y = p_c) should have
Re h_K = -|h_K|: a check of the predicted phase.

Reads results/resonances_E*.npz and results/islands_compare.txt; writes
results/islands_phase_line.npz (the per-point torus data),
results/islands_phase.txt and figures/islands_phase.png

Usage: python scripts/islands_phase.py           build 6 x 70 tori (Pool(12); ~3.5 s per torus,
                                                  i.e. ~25 min on one core), table + figure
       python scripts/islands_phase.py --serial  same without a process pool
       python scripts/islands_phase.py --plot    redraw from results/islands_phase_line.npz
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from todahh.toda_torus import TodaTorus  # noqa: E402
from todahh import plotstyle as ps  # noqa: E402
from islands_compare import hh_point, I_on_line  # noqa: E402
from resonances import ENERGIES  # noqa: E402

N_LINE = 70
K = np.array([0, 3])
LINE = ROOT / "results" / "islands_phase_line.npz"
HEADER = "E HH_in HH_out maxwidth_in maxwidth_out phase_in phase_out Re(h)/|h|_at_centre"


def torus_info(args):
    E, py = args
    z = hh_point(E, 0.0, py)
    try:
        T = TodaTorus(z)
        c, k, _ = T.fourier(n=32)
        h = c[K[0] % 32, K[1] % 32]
        return dict(py=py, I=T.I, h=h, OmI=T.OmegaI, Om=T.Omega, ok=True)
    except Exception as ex:
        return dict(py=py, ok=False, err=str(ex))


def line_points(E):
    pc = np.sqrt(2 * E) / 2
    pmax = np.sqrt(2 * E)
    return np.linspace(0.25 * pc, min(1.9 * pc, 0.97 * pmax), N_LINE)


def build_tori(serial=False, energies=ENERGIES, out_path=LINE):
    """The expensive step: one Toda torus (and its h_K) per point of the line."""
    spans = {E: line_points(E) for E in energies}
    tasks = [(E, p) for E in energies for p in spans[E]]
    if serial:
        out = [torus_info(t) for t in tasks]
    else:
        from multiprocessing import Pool
        with Pool(12) as pool:
            out = pool.map(torus_info, tasks, chunksize=2)
    E_all = np.array([t[0] for t in tasks])
    np.savez(out_path, E=E_all, py=np.array([o["py"] for o in out]),
             ok=np.array([o["ok"] for o in out]),
             h=np.array([o["h"] if o["ok"] else np.nan for o in out], complex),
             OmI=np.array([o["OmI"] if o["ok"] else [np.nan, np.nan] for o in out]))
    return out_path


def pendulum_line(E, L):
    """Pendulum energy along y = 0 at energy E from the saved torus data L."""
    d = np.load(ROOT / "results" / f"resonances_E{E:.5f}.npz")
    i = np.nonzero((d["res_k"] == K).all(1))[0][0]
    Ir, G, hK = float(d["res_I"][i]), float(d["res_G"][i]), float(d["res_hK"][i])
    m = (np.abs(L["E"] - E) < 1e-12) & L["ok"]
    py, h, OmI = L["py"][m], L["h"][m], L["OmI"][m]
    I = np.array([I_on_line(E, p) for p in py])
    # K.Omega^I at the resonant torus: use the torus nearest the centre
    pc = np.sqrt(2 * E) / 2
    j0 = np.argmin(abs(py - pc))
    kOI = abs(K @ OmI[j0])
    p = (I - Ir) / kOI
    V = 2 * h.real
    Hp = 0.5 * G * p ** 2 + V
    inside = Hp < 2 * hK
    if inside.any():
        idx = np.nonzero(inside)[0]
        lo, hi = py[idx.min()], py[idx.max()]
    else:
        lo = hi = np.nan
    phase_ok = V[j0] / (2 * abs(h[j0]))
    return dict(py=py, Hp=Hp, hK=hK, G=G, lo=lo, hi=hi, phase_ok=phase_ok, pc=pc)


def table(L):
    meas = np.loadtxt(ROOT / "results" / "islands_compare.txt")
    rows = []
    for E in ENERGIES:
        r = pendulum_line(E, L)
        m = meas[np.argmin(abs(meas[:, 0] - E))]
        rows.append((E, m[2], m[3], m[4], m[5], r["lo"], r["hi"], r["phase_ok"]))
        print(f"E={E:.4f}: HH [{m[2]:.4f}, {m[3]:.4f}] w={m[3] - m[2]:.4f} | max-width pred "
              f"[{m[4]:.4f}, {m[5]:.4f}] w={m[5] - m[4]:.4f} | full pendulum [{r['lo']:.4f}, "
              f"{r['hi']:.4f}] w={r['hi'] - r['lo']:.4f} | Re h/|h| at centre = {r['phase_ok']:+.3f}",
              flush=True)
    R = np.array(rows)
    np.savetxt(ROOT / "results" / "islands_phase.txt", R, fmt="%.5g", header=HEADER)
    return R


def plot(L, R, out=ROOT / "figures" / "islands_phase.png", energies=ENERGIES):
    ps.use()
    fig = plt.figure(figsize=(17, 9.4), layout="constrained")
    gs = fig.add_gridspec(2, 4, width_ratios=[1, 1, 1, 1.15])
    panels = [fig.add_subplot(gs[r, c]) for r in range(2) for c in range(3)]
    for a, E in zip(panels, energies):
        r = pendulum_line(E, L)
        row = R[np.argmin(abs(R[:, 0] - E))]
        y = r["Hp"] / (2 * r["hK"])
        a.axvspan(row[1], row[2], color="C0", alpha=0.18, lw=0)
        a.plot(r["py"], y, "-", color="k", lw=1.6)
        a.fill_between(r["py"], y, 1, where=y < 1, color="C3", alpha=0.35, lw=0, interpolate=True)
        a.axhline(1, color="C3", lw=1, ls="--")
        a.plot([row[3], row[4]], [1, 1], "x", ms=8, mew=2, color="C1", zorder=5)
        a.axvline(r["pc"], color="C2", lw=1, ls=":")
        a.set_ylim(-1.5, 4)
        a.set_title(f"E = {E:.4f}   width: HH {row[2] - row[1]:.3f}, "
                    f"pendulum {row[6] - row[5]:.3f}", fontsize=10)
        a.set_xlabel("p_y on the line y = 0   (section x = 0, p_x > 0)")
        a.set_ylabel("pendulum energy  H_pend / 2|h_K|")
    b = fig.add_subplot(gs[0, 3])
    b.plot(R[:, 0], R[:, 2] - R[:, 1], "o-", color="k", label="HH measured (separatrix)")
    b.plot(R[:, 0], R[:, 4] - R[:, 3], "x--", color="C1", mew=2, ms=8,
           label="pendulum, maximum width (no phase)")
    b.plot(R[:, 0], R[:, 6] - R[:, 5], "^-", color="C3", label="pendulum with resonance phase")
    b.axvline(0.135, color="0.6", ls=":", lw=1)
    b.text(0.1345, 0.085, "stable triple orbit\nturns unstable", ha="right", fontsize=8, color="0.35")
    b.set(xlabel="energy E", ylabel="island width on the line y = 0  (Δp_y)",
          title="Width of the (0,3) island vs E")
    b.legend(loc="upper left", fontsize=8)
    leg = fig.add_subplot(gs[1, 3])
    leg.axis("off")
    handles = [
        plt.Line2D([], [], color="k", lw=1.6,
                   label="H_pend = ½ G p² + 2 Re h_K  on the torus through each point"),
        plt.Line2D([], [], color="C3", lw=1, ls="--", label="separatrix level H_pend = 2|h_K|"),
        plt.matplotlib.patches.Patch(color="C3", alpha=0.35,
                                     label="predicted island interior (H_pend < 2|h_K|)"),
        plt.matplotlib.patches.Patch(color="C0", alpha=0.18,
                                     label="HH island on y = 0 (from the X-point manifolds)"),
        plt.Line2D([], [], ls="none", marker="x", ms=8, mew=2, color="C1",
                   label="edges of the maximum-width prediction"),
        plt.Line2D([], [], color="C2", lw=1, ls=":",
                   label="island centre p_y = √(2E)/2 (stable triple orbit)"),
    ]
    leg.legend(handles=handles, loc="upper left", fontsize=8.5, title="symbols in the six panels",
               title_fontsize=9)
    leg.text(0.0, 0.5,
             "p = (I − I_r) / |K·Ω^I| is the resonant action (I = Hénon's\n"
             "integral of the point, I_r = 0 on the resonant torus).\n"
             "Each torus is built through the point itself, so its angles\n"
             "are 0 there and the resonant term of Δ is 2 Re h_K.\n"
             "Re h_K / |h_K| at the island centre, E = 0.03 ... 0.145:\n  "
             + ", ".join(f"{v:+.4f}" for v in R[:, 7]) + "\n"
             "(−1 = stable point exactly on the line orbit).\n"
             "Above E ≈ 0.135 the HH island breaks up: the pendulum\n"
             "cannot follow (E = 0.145 fails).",
             transform=leg.transAxes, va="top", fontsize=8.5, color="0.2")
    fig.suptitle("Full pendulum with the resonance phase: where along y = 0 does the (0,3) "
                 "triple-orbit island lie, and how wide is it?\n"
                 "Predicted interior (red) vs HH island (blue); island width vs E on the right",
                 fontsize=12)
    fig.savefig(out)


def main():
    if "--plot" not in sys.argv:
        build_tori(serial="--serial" in sys.argv)
    L = np.load(LINE)
    R = table(L)
    plot(L, R)


if __name__ == "__main__":
    main()

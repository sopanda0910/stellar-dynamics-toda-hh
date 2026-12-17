"""Figures for docs/resonance_overlap/: how resonance overlap (Chirikov's criterion) produces HH's chaos.

  overlap_story__one_resonance.png  one resonance on its own: the 1/5 chain at HH energy E = 0.105.
      (a) The pendulum that perturbation theory gives near the resonant torus, H = (1/2) G p^2 + 2|h_K| cos psi, as a phase
          portrait in the resonant angle psi and the enclosed section area (|h_K|, G from torus mapping). Inside the
          separatrix orbits librate: the islands. Outside they circulate: intact tori.
      (b) HH's section near the chain (numerical): orbits locked in the 1/5 islands, tori just inside and just outside, and an
          orbit started next to the unstable periodic orbit, which stays in a thin chaotic layer along the separatrix. Over
          them, the separatrix the theory predicts, drawn through the fitted torus maps.
      (c) Rotation number against enclosed area for HH's tori either side, with the predicted full width W and the
          angle-averaged width (2/pi) W: the gap the islands cut in the tori.
  overlap_story__s_along_chains.png  why chaos sits next to separatrices. For every pair of neighbouring primary chains
      (1/5-1/8-1/11-... on the loop side; 1/6-1/7-1/8-... in the island), the overlap parameter
      s = (half-width 1 + half-width 2) / separation, from perturbation theory about H_ref (second order), plotted against
      the pair's distance from H_ref's separatrix (in enclosed area). Lines s = 2/3 and 1. Vertical lines: where HH's last
      regular torus is, measured from the same separatrix; triangles: the edge the 2/3 rule predicts (the inner edge of the
      innermost chain of the overlapping cluster). Three HH energies.
Usage: .venv/Scripts/python scripts/overlap_story.py
"""
import pickle
import sys
from fractions import Fraction
from pathlib import Path

if "--k7" not in sys.argv:
    sys.argv.append("--k7")
import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from chaotic_layer import layer_edge, hh_edge  # noqa: E402
from second_order_layer import primaries  # noqa: E402
from todahh.potentials import phi_hh, force_hh  # noqa: E402

ENERGIES = (0.0833, 0.105, 0.125)
ECOL = {0.0833: "#1f6fd1", 0.105: "#2a9d5c", 0.125: "#d6303a"}


def hh_section(E, y, py, t_end):
    """Section crossings (y, p_y) of the HH orbit from (y, p_y) on x = 0, p_x > 0."""
    def rhs(t, w):
        fx, fy = force_hh(w[0], w[1])
        return [w[2], w[3], fx, fy]
    ev = lambda t, w: w[0]
    ev.direction = 1
    w0 = [0, y, np.sqrt(2 * (E - phi_hh(0, y)) - py * py), py]
    s = solve_ivp(rhs, (0, t_end), w0, method="DOP853", rtol=1e-11, atol=1e-12, events=ev)
    return s.y_events[0][s.t_events[0] > 1e-6][:, [1, 3]]


def one_resonance():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from todahh import plotstyle as ps
    from overlap_vs_chaos import orbit_points, loop_centre
    ps.use()
    E = 0.105
    r = pickle.loads((ROOT / "results" / f"resonance_overlap_E{E:.4f}.pkl").read_bytes())["1/5"]
    cur = pickle.loads((ROOT / "results" / "resonance_overlap_curves.pkl").read_bytes())[(E, "1/5")]
    sc = np.sqrt(r["KAP"]) / r["A_M"]
    hK, G, q = abs(r["hK"]), r["G"], r["q"]
    fig, ax = plt.subplots(1, 3, figsize=(17.5, 5.6), layout="constrained", gridspec_kw=dict(width_ratios=[1, 1.15, 1]))
    # (a) pendulum phase portrait, vertical axis converted to enclosed area: A - A_res = 2 pi q p sc
    a = ax[0]
    psi = np.linspace(-np.pi, 3 * np.pi, 500)
    dA = np.linspace(-0.032, 0.032, 400)
    PS, DA = np.meshgrid(psi, dA)
    P = DA / (2 * np.pi * q * sc)
    Hp = 0.5 * G * P ** 2 + 2 * hK * np.cos(PS)
    a.contour(PS, DA, Hp, levels=np.linspace(Hp.min(), Hp.max(), 26), colors="0.6", linewidths=0.7)
    a.contourf(PS, DA, Hp, levels=[Hp.min(), 2 * hK], colors=["#5aa2ff"], alpha=0.35)
    a.contour(PS, DA, Hp, levels=[2 * hK], colors="#1f6fd1", linewidths=2)
    a.plot([np.pi], [0], "o", color="#1f6fd1", mec="k", ms=8)
    a.plot([0, 2 * np.pi], [0, 0], "x", color="#d6303a", ms=10, mew=2.5)
    a.axhline(r["W"] / 2, color="k", ls=":", lw=1); a.axhline(-r["W"] / 2, color="k", ls=":", lw=1)
    a.text(np.pi, r["W"] / 2 + 0.0015, "full width W", ha="center", fontsize=9)
    a.text(np.pi, -0.026, "librating: trapped\nin the islands", ha="center", fontsize=9, color="#1f6fd1")
    a.text(-0.6, 0.026, "circulating: intact tori", fontsize=9, color="0.35")
    a.set(xlabel="resonant angle ψ = K·θ′ + arg h_K", ylabel="enclosed area − area of the resonant torus (HH units)",
          xticks=[-np.pi, 0, np.pi, 2 * np.pi, 3 * np.pi], xticklabels=["−π", "0", "π", "2π", "3π"],
          title="(a) Theory: the pendulum of one resonance\n(●: island centre, ×: X point, blue: islands)")
    # (b) HH's section near the chain
    b = ax[1]
    pts = {}
    for kind in ("elliptic", "hyperbolic"):
        R = pickle.loads((ROOT / "results" / "hh_chain_continuation_1-5.pkl").read_bytes())[kind]
        Ek = min(R, key=lambda e: abs(e - E))
        pts[kind] = orbit_points(R[Ek]["z"], 5, E)
    ze, zh = pts["elliptic"], pts["hyperbolic"]
    zn = zh[np.argmin(np.hypot(*(zh - ze[0]).T))]
    for f, col in ((0.2, "#1f6fd1"), (0.5, "#1f6fd1"), (0.8, "#1f6fd1")):           # inside the islands
        S = hh_section(E, *(ze[0] + f * (zn - ze[0])), 1500.0)
        b.plot(*S.T, ".", ms=1.5, color=col)
    seq = pickle.loads((ROOT / "results" / "chirikov_sequence.pkl").read_bytes())
    d = min(seq, key=lambda x: abs(x["E"] - E))
    tor = sorted([o for o in d["orbits"] if o["kind"] == "torus"], key=lambda o: abs(o["rho"] - 0.2))
    above = [o for o in tor if o["rho"] > 0.2][:2]; below = [o for o in tor if o["rho"] < 0.2][:2]
    for o in above + below:                                                            # intact tori either side
        b.plot(o["y"], o["py"], ".", ms=0.8, color="0.45")
    S = hh_section(E, *(zh[0] + 1e-5), 3000.0)                                          # next to the X point
    b.plot(*S.T, ".", ms=1.2, color="k")
    b.plot(*ze.T, "o", color="#1f6fd1", mec="k", ms=7); b.plot(*zh.T, "x", color="#d6303a", ms=9, mew=2.5)
    for k in ("outer", "inner"):
        b.plot(*cur[k].T, "-", color="#1f6fd1", lw=1.2, alpha=0.9)
    b.plot([], [], ".", color="#1f6fd1", ms=8, label="HH orbits trapped in the 1/5 islands")
    b.plot([], [], ".", color="0.45", ms=8, label="HH tori just inside and outside the chain")
    b.plot([], [], ".", color="k", ms=8, label="HH orbit started at the X point: thin chaotic layer")
    b.plot([], [], "-", color="#1f6fd1", lw=1.2, label="separatrix predicted by torus mapping")
    b.set(xlabel=ps.SECTION_Y, ylabel=ps.SECTION_PY, xlim=(-0.02, 0.56), ylim=(-0.2, 0.2),
          title="(b) HH (numerical) near the chain, with the predicted separatrix")
    b.legend(fontsize=8, loc="lower center")
    # (c) rho(A): the gap the chain cuts in HH's tori
    c = ax[2]
    H = np.load(ROOT / "results" / f"hh_rho_area_E{E:.4f}.npz")["rows"]
    h = H[(H[:, 0] == 0) & (np.abs(H[:, 2] - r["A_c"]) < 0.05)]
    locked = np.array([abs(Fraction(x).limit_denominator(40) - x) < 1e-4 for x in h[:, 1]])
    c.plot(h[~locked, 2], h[~locked, 1], ".", color="0.35", ms=4, label="HH regular tori")
    c.plot(h[locked, 2], h[locked, 1], ".", color="C1", ms=4, label="HH orbits locked in chains")
    c.axvspan(r["A_c"] - r["W"] / 2, r["A_c"] + r["W"] / 2, color="#5aa2ff", alpha=0.18, lw=0, label="theory: full width W")
    c.axvspan(r["A_c"] - r["W"] / np.pi, r["A_c"] + r["W"] / np.pi, color="#5aa2ff", alpha=0.35, lw=0,
              label="theory: area the islands take, (2/π) W")
    c.axhline(0.2, color="0.6", lw=0.7)
    c.set(xlabel="enclosed section area about the loop orbit (HH units)", ylabel="rotation number ρ about the loop orbit",
          title="(c) The gap the islands cut in HH's tori")
    c.legend(fontsize=8, loc="upper right")
    fig.suptitle("One resonance on its own: the 1/5 chain at HH energy E = 0.105. Islands bounded by a separatrix; "
                 "intact tori on both sides; chaos only in a thin layer along the separatrix", fontsize=12)
    fig.savefig(ps.figpath("overlap_story__one_resonance.png"))


def s_along_chains():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from todahh import plotstyle as ps
    ps.use()
    fig, ax = plt.subplots(1, 2, figsize=(15, 5.8), layout="constrained", sharey=True)
    out = ["# s of neighbouring primary chains (2nd order about H_ref); edges in enclosed area (HH units)",
           "# E side A_sx edge_2/3 HH_last_torus | pairs: label s distance_from_separatrix"]
    for a, (kind, code, title) in zip(ax, (("circ", 0, "loop side: chains 1/5, 1/8, 1/11, … round the loop orbit"),
                                         ("lib", 1, "island side: chains 1/6, 1/7, 1/8, … round the stable triple orbit"))):
        for E in ENERGIES:
            L = pickle.loads((ROOT / "results" / f"second_order_layer_k7_E{E:.4f}.pkl").read_bytes())
            R = L[kind]
            prim = sorted([c for c in primaries(R["ch"], "dA") if c["mn"][0] == 1], key=lambda c: c["A"])
            x, s, lab = [], [], []
            for c1, c2 in zip(prim[:-1], prim[1:]):
                x.append(R["A_sx"] - 0.5 * (c1["A"] + c2["A"]))
                s.append((c1["dA"] + c2["dA"]) / abs(c2["A"] - c1["A"]))
                lab.append(f"{c1['p']}/{c1['q']}–{c2['p']}/{c2['q']}")
            x, s = np.array(x), np.array(s)
            ok = x > 0
            a.plot(x[ok], s[ok], "o-", color=ECOL[E], ms=5, label=f"HH energy E = {E}: neighbouring chains")
            for xi, si, li in list(zip(x[ok], s[ok], lab))[:3]:
                if 0.06 < si < 50:                               # label only points inside the axes
                    a.text(xi * 0.92, si * 1.12, li, fontsize=7.5, color=ECOL[E], va="bottom")
            # the edge Chirikov's 2/3 rule predicts (inner edge of the innermost chain of the overlapping cluster)
            edge, _ = layer_edge(prim, R["A_sx"], 2 / 3)
            a.plot(R["A_sx"] - edge, 0.055, "^", color=ECOL[E], ms=11, mec="k", clip_on=False, zorder=5)
            H = np.load(ROOT / "results" / f"hh_rho_area_E{E:.4f}.npz")["rows"]
            e_hh, _, _ = hh_edge(H[H[:, 0] == code], 2 * R["A_sx"] if kind == "lib" else 1.5 * R["A_sx"])
            out.append(f"{E:.4f} {kind} {R['A_sx']:.4f} {edge:.4f} {e_hh:.4f} | " +
                       "; ".join(f"{li} {si:.3f} {xi:.2e}" for xi, si, li in zip(x, s, lab)))
            if R["A_sx"] - e_hh > 0:
                a.axvline(R["A_sx"] - e_hh, color=ECOL[E], ls="--", lw=1.3)
        for v, t in ((2 / 3, "s = 2/3"), (1, "s = 1: islands touch")):
            a.axhline(v, color="k", lw=0.9, ls=":")
            a.text(1.2e-4, v * 1.07, t, fontsize=9)
        a.set(xscale="log", yscale="log", xlim=(1e-4, 0.3), ylim=(0.05, 60),
              xlabel="distance from H_ref's separatrix, in enclosed area (HH units; log scale)", title=title)
        a.invert_xaxis()
        a.plot([], [], "--", color="0.3", lw=1.3, label="HH's last regular torus (numerical)")
        a.plot([], [], "^", color="0.6", mec="k", ms=9, label="edge predicted by the 2/3 rule")
    (ROOT / "results" / "overlap_story_s_along_chains.txt").write_text("\n".join(out) + "\n", encoding="utf-8")
    ax[0].set_ylabel("overlap parameter s of neighbouring chains (log scale)")
    ax[0].legend(fontsize=8.5, loc="upper left")
    fig.suptitle("Why HH is chaotic next to the separatrix: approaching it, the chains crowd together and their overlap "
                 "s grows without bound. HH's tori end where s passes about 2/3", fontsize=12)
    fig.savefig(ps.figpath("overlap_story__s_along_chains.png"))


if __name__ == "__main__":
    s_along_chains()
    one_resonance()

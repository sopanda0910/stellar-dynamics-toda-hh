"""Island chains from torus mapping drawn on the section, next to HH's own section: is HH chaotic where the islands overlap?

For each chain (1/5, 2/13, 1/8; scripts/resonance_overlap_map.py) the pendulum H'(J') + 2|h_K| cos(psi) in the mapped tori's
new variables has the separatrix (DERIVATIONS section 7)
    J' = J'_res + K p,   p = +-sqrt( 4|h_K|/|G| (1 - sgn(G) cos psi) ),   psi = K.theta' + arg h_K.
Both branches are surfaces in phase space. Each is drawn exactly as a mapped torus is: on the grid of toy angles theta_T,
solve theta' = theta_T + dS/dJ'(theta_T; J') with J' on the separatrix (fixed-point iteration), take J_T = J' + dS/dtheta_T,
the toy point z(theta_T, J_T), the point transformation, and the crossing with x = 0, p_x > 0. The map parameters at J' come
from a quadratic fit over the 15 fitted tori around each chain. The two branches bound the chain's islands; the region
between them is filled.

Figures (figures/10_torus_mapping/):
  torus_mapping__overlap_theory_vs_hh.png  rows: HH energy E = 0.105, 0.115, 0.125. Left: the islands from torus mapping.
      Right: HH's section (numerical; results/chirikov_sequence.pkl) with the same separatrices outlined.
  torus_mapping__overlap_bounce.png  E = 0.125: the chaotic orbit of chaotic_orbit_overlap.py over the predicted islands,
      each crossing coloured by where the orbit is at that time (from its running rotation number, mean over 24 crossings:
      within 0.012 of 1/5 or 1/8, within 0.006 of 2/13, between them, or below 0.05 = the outer chaotic sea), and the
      running rotation number against time in the same colours.
Curves cached in results/resonance_overlap_curves.pkl.   Usage: .venv/Scripts/python scripts/resonance_overlap_figs.py
"""
import pickle
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
import torus_mapping as tm  # noqa: E402
import torus_mapping_scan as sc  # noqa: E402
import point_transform as ptm  # noqa: E402

ENERGIES = (0.105, 0.115, 0.125)        # mapped energies; the section figure shows PLOT_E
PLOT_E = (0.105, 0.125)                 # 0.115 has no separatrix-layer prediction (no H_ref chain catalogue there)
CACHE = ROOT / "results" / "resonance_overlap_curves.pkl"
COL = {"1/5": "C0", "2/13": "C4", "1/8": "C3"}


def param_model(r):
    """Quadratic model of every map parameter in J' over the 15 fitted tori: returns P(J1, J2), dP/dJ1, dP/dJ2,
    each of shape (n_params, ...) for arrays J1, J2."""
    X = np.array([[A, A - B] for (A, B) in r["keys"]]); m = X.mean(0); Xc = X - m
    V = np.column_stack([np.ones(len(X)), Xc, Xc[:, 0] ** 2, Xc[:, 0] * Xc[:, 1], Xc[:, 1] ** 2])
    co, *_ = np.linalg.lstsq(V, r["P"], rcond=None)                 # (6, n_params)

    def model(J1, J2):
        d1, d2 = J1 - m[0], J2 - m[1]
        e = lambda k: co[k][:, None, None]
        P = e(0) + e(1) * d1 + e(2) * d2 + e(3) * d1 ** 2 + e(4) * d1 * d2 + e(5) * d2 ** 2
        P1 = e(1) + 2 * e(3) * d1 + e(4) * d2
        P2 = e(2) + e(4) * d1 + 2 * e(5) * d2
        return P, P1, P2
    return model


def separatrix_section(r, sigma, p_scale=1.0, iters=6, fixed_p=None):
    """Section curve (HH units) of the separatrix branch sigma = +1 / -1 of chain r (p_scale = 0 gives the resonant torus).
    With fixed_p, J' = J'_res + K fixed_p everywhere instead: a single fitted torus (smooth), not a separatrix."""
    sc.configure(r["E"])
    K = r["K"]; N = tm.mode_set(K, r["N1"], 24); M = len(N)
    d = np.load(r["toy_file"]); toy = tm.Toy(d["A"], d["S"], d["Z"])
    model = param_model(r)
    ph = np.tensordot(N[:, 0], tm.T1, 0) + np.tensordot(N[:, 1], tm.T2, 0)
    C, S = np.cos(ph), np.sin(ph)
    amp = 4 * abs(r["hK"]) / abs(r["G"])
    J1 = np.full(tm.T1.shape, r["Jres"][0]); J2 = np.full(tm.T1.shape, r["Jres"][1])
    for _ in range(iters):                                           # theta' and J' consistent on the separatrix
        P, P1, P2 = model(J1, J2)
        t1 = tm.T1 + (P1[1:M + 1] * S).sum(0) + (P1[M + 1:] * C).sum(0)
        t2 = tm.T2 + (P2[1:M + 1] * S).sum(0) + (P2[M + 1:] * C).sum(0)
        psi = K[0] * t1 + K[1] * t2 + np.angle(r["hK"])
        p = sigma * p_scale * np.sqrt(np.maximum(amp * (1 - np.sign(r["G"]) * np.cos(psi)), 0))
        if fixed_p is not None:
            p = np.full(tm.T1.shape, fixed_p)
        J1, J2 = r["Jres"][0] + K[0] * p, r["Jres"][1] + K[1] * p
    P, _, _ = model(J1, J2)
    s, c = P[1:M + 1], P[M + 1:]
    J1T = J1 + (N[:, 0, None, None] * (s * C - c * S)).sum(0)       # J_T = J' + dS/dtheta_T
    J2T = J2 + (N[:, 1, None, None] * (s * C - c * S)).sum(0)
    Z = ptm.transform(toy(J1T, J2T)[0], np.asarray(r["c_pt"]))
    curve = tm.section_curve(Z, n2=160)
    return curve * np.array([1 / r["A_M"], np.sqrt(r["KAP"])])


def order(P):
    c = P.mean(0)
    o = np.argsort(np.arctan2(P[:, 1] - c[1], P[:, 0] - c[0]))
    return np.vstack([P[o], P[o[:1]]])


def compute():
    out = {}
    for E in ENERGIES:
        f = ROOT / "results" / f"resonance_overlap_E{E:.4f}.pkl"
        if not f.exists():
            print(f"missing {f.name}: run resonance_overlap_map.py {E}"); continue
        R = pickle.loads(f.read_bytes())
        for name, r in R.items():
            # the fitted tori half the full width away in enclosed area: A = 2 pi q p SC, so p = (W / 2) / (2 pi q SC)
            pW = r["W"] / 2 / (2 * np.pi * r["q"] * np.sqrt(r["KAP"]) / r["A_M"])
            out[(E, name)] = dict(outer=order(separatrix_section(r, +1)), inner=order(separatrix_section(r, -1)),
                                  centre=order(separatrix_section(r, +1, p_scale=0.0)), W=r["W"], A_c=r["A_c"],
                                  band_out=order(separatrix_section(r, +1, fixed_p=+pW)),
                                  band_in=order(separatrix_section(r, +1, fixed_p=-pW)))
            print(f"E={E} {name}: separatrix drawn", flush=True)
    CACHE.write_bytes(pickle.dumps(out))
    return out


def fill_islands(a, cur, col, alpha=0.35, outline=False):
    """Fill the region between the two separatrix branches (inner curve reversed, so the nonzero rule fills only the
    band between them) and/or outline them."""
    from matplotlib.path import Path as MPath
    from matplotlib.patches import PathPatch
    if outline:
        for k in ("outer", "inner"):
            a.plot(*cur[k].T, "-", color=col, lw=1.0)
        return
    verts = np.vstack([cur["outer"], cur["inner"][::-1]])          # opposite senses: only the band between is filled
    codes = np.r_[[MPath.MOVETO], [MPath.LINETO] * (len(cur["outer"]) - 1),
                  [MPath.MOVETO], [MPath.LINETO] * (len(cur["inner"]) - 1)]
    a.add_patch(PathPatch(MPath(verts, codes), facecolor=col, alpha=alpha, lw=0, fill=True))
    for k in ("outer", "inner"):
        a.plot(*cur[k].T, "-", color=col, lw=0.8)


def band(a, cur, col, fill=True):
    """A chain's band: the region between the fitted tori half its full width W inside and outside its resonant torus."""
    from matplotlib.path import Path as MPath
    from matplotlib.patches import PathPatch
    o, i = cur["band_out"], cur["band_in"]
    if fill:
        verts = np.vstack([o, i[::-1]])                       # opposite senses: only the band between is filled
        codes = np.r_[[MPath.MOVETO], [MPath.LINETO] * (len(o) - 1), [MPath.MOVETO], [MPath.LINETO] * (len(i) - 1)]
        a.add_patch(PathPatch(MPath(verts, codes), facecolor=col, alpha=0.45, lw=0))
    for c in (o, i):
        a.plot(*c.T, "-", color=col, lw=1.0)


def plot(D):
    """Section figure: theory (left) and HH (right) at each energy with torus-mapping results."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    from todahh import plotstyle as ps
    from todahh.potentials import phi_hh
    import overlap_chaos_map as ocm
    ps.use()
    seq = pickle.loads((ROOT / "results" / "chirikov_sequence.pkl").read_bytes())
    Es = [E for E in PLOT_E if (E, "1/5") in D and "band_out" in D[(E, "1/5")]]
    fig, ax = plt.subplots(len(Es), 2, figsize=(13.5, 6.2 * len(Es)), layout="constrained", squeeze=False)
    for row, E in zip(ax, Es):
        yb = np.linspace(-0.6, 0.8, 600); pb = np.sqrt(np.maximum(2 * (E - phi_hh(0 * yb, yb)), 0))
        ok = pb > 0
        TMAP = ocm.theory_map(E)
        for a in row:
            a.plot(np.r_[yb[ok], yb[ok][::-1]], np.r_[pb[ok], -pb[ok][::-1]], "k-", lw=0.8)
            a.set(xlim=(-0.42, 0.65), ylim=(-0.46, 0.46), xlabel=ps.SECTION_Y, ylabel=ps.SECTION_PY)
        # ---- theory
        a = row[0]
        if TMAP is not None:
            Y, PY, m, T = TMAP
            Z = np.where(m & (T == 3), 1.0, np.nan)
            a.pcolormesh(Y, PY, Z, cmap=ListedColormap(["#d6303a"]), alpha=0.35, shading="nearest", rasterized=True)
            a.plot([], [], "s", color="#d6303a", alpha=0.4, ms=10,
                   label="chains overlap near the triple-orbit separatrix: predicted chaotic (PT about H_ref)")
        for name in ("1/5", "2/13", "1/8"):
            band(a, D[(E, name)], COL[name])
            a.plot([], [], "s", color=COL[name], alpha=0.5, ms=10,
                   label=f"{name} chain: band of tori its islands destroy (torus mapping, W = {D[(E, name)]['W']:.3f})")
        a.set_title(f"Theory, HH energy E = {E}" + ("" if TMAP is not None else "  (separatrix layer not computed here)"))
        a.legend(fontsize=8, loc="lower left")
        # ---- HH
        a = row[1]
        d = min(seq, key=lambda x: abs(x["E"] - E))
        cmf = ROOT / "results" / f"chaosmap_hh_E{E:.5f}_n120_T3000.npz"
        if cmf.exists():                                   # the whole section: SALI map, chaotic pixels dark
            cm = np.load(cmf)
            Zc = np.where(cm["mask"].astype(bool) & cm["chaotic"].astype(bool), 1.0, np.nan)
            a.pcolormesh(cm["Y"], cm["PY"], Zc, cmap=ListedColormap(["0.15"]), alpha=0.55, shading="nearest",
                         rasterized=True)
        for o in d["orbits"]:
            if o["kind"] == "locked":
                a.plot(o["y"], o["py"], ".", color="C1", ms=0.9, rasterized=True)
            elif o["kind"] != "chaotic":
                a.plot(o["y"], o["py"], ".", color="0.6", ms=0.5, rasterized=True)
            else:
                a.plot(o["y"], o["py"], ".", color="k", ms=1.0, alpha=0.6, rasterized=True)
        if TMAP is not None:
            Y, PY, m, T = TMAP
            a.contour(Y, PY, np.where(m, (T == 3).astype(float), 0), levels=[0.5], colors="#d6303a", linewidths=1.3)
        for name in ("1/5", "2/13", "1/8"):
            band(a, D[(E, name)], COL[name], fill=False)
        a.plot([], [], "s", color="0.2", alpha=0.6, ms=10, label="HH chaotic (SALI map and orbits)")
        a.plot([], [], ".", color="C1", ms=6, label="HH orbits locked in chains")
        a.plot([], [], ".", color="0.6", ms=6, label="HH regular tori")
        a.plot([], [], "-", color="0.3", lw=1, label="theory outlines from the left panel")
        a.set_title(f"HH, numerical orbits: E = {E}")
        a.legend(fontsize=8, loc="lower left")
    fig.suptitle("Where theory says resonances overlap (left) and where HH is chaotic (right); section x = 0, p_x > 0, "
                 "HH units", fontsize=12)
    fig.savefig(ps.figpath("torus_mapping__overlap_theory_vs_hh.png"))


def classify(rho):
    """Where the orbit is, from its running rotation number."""
    return np.select([rho < 0.05, np.abs(rho - 0.2) < 0.012, np.abs(rho - 2 / 13) < 0.006, np.abs(rho - 0.125) < 0.012],
                     ["sea", "1/5", "2/13", "1/8"], "between")


def plot_bounce(D, E=0.125):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from todahh import plotstyle as ps
    import chaotic_orbit_overlap as co
    from overlap_vs_chaos import loop_centre
    ps.use()
    co.E = E
    s_ = co.run(co.Y0, co.T_RUN, dense=False)
    k = s_.t_events[0] > 1e-6
    tc, C = s_.t_events[0][k], s_.y_events[0][k][:, [1, 3]]
    rho = co.running_rho(C[:, 0], C[:, 1], loop_centre(E))
    h = co.WIN // 2
    Cr, tr = C[h:h + len(rho)], tc[h:h + len(rho)]
    cls = classify(rho)
    cols = {"1/5": COL["1/5"], "2/13": COL["2/13"], "1/8": COL["1/8"], "between": "0.55", "sea": "k"}
    labs = {"1/5": "near the 1/5 chain", "2/13": "near the 2/13 chain", "1/8": "near the 1/8 chain",
            "between": "between the chains", "sea": "outer chaotic sea (not circling the loop orbit)"}
    fig = plt.figure(figsize=(16, 6.8), layout="constrained")
    g = fig.add_gridspec(1, 2, width_ratios=[1, 1.5])
    a = fig.add_subplot(g[0])
    for name in ("1/5", "2/13", "1/8"):
        band(a, D[(E, name)], COL[name])                      # band of tori each chain's islands destroy
    for c in ("sea", "between", "1/8", "2/13", "1/5"):
        m = cls == c
        a.plot(Cr[m, 0], Cr[m, 1], ".", ms=1.6 if c in ("sea", "between") else 2.4, color=cols[c], label=labs[c],
               rasterized=True)
    a.set(xlim=(-0.35, 0.65), ylim=(-0.42, 0.42), xlabel=ps.SECTION_Y, ylabel=ps.SECTION_PY,
          title=f"One chaotic orbit over the predicted islands, HH energy E = {E}")
    a.legend(fontsize=8.5, loc="lower left", markerscale=4)
    b = fig.add_subplot(g[1])
    for c in ("sea", "between", "1/8", "2/13", "1/5"):
        m = cls == c
        b.plot(tr[m], rho[m], ".", ms=1.2, color=cols[c])
    for v, n in ((0.2, "1/5"), (2 / 13, "2/13"), (0.125, "1/8")):
        b.axhline(v, color=COL[n], ls="--", lw=1)
        b.text(tr[-1], v, f" {n}", color=COL[n], va="center", fontsize=10)
    b.set(xlabel="time (HH units)", ylabel="running rotation number ρ (mean over 24 crossings)", ylim=(0, 0.25),
          title="The same orbit in time: it moves from resonance to resonance through the overlap zone")
    fig.suptitle("Islands from torus mapping (shaded) and one numerically integrated chaotic HH orbit, coloured by "
                 "where it is (section x = 0, p_x > 0)", fontsize=12)
    fig.savefig(ps.figpath("torus_mapping__overlap_bounce.png"))
    frac = {c: float(np.mean(cls == c)) for c in labs}
    print("time fractions:", {c: round(v, 3) for c, v in frac.items()})


if __name__ == "__main__":
    D = pickle.loads(CACHE.read_bytes()) if CACHE.exists() and "--recompute" not in sys.argv else compute()
    plot(D)
    if (0.125, "1/5") in D:
        plot_bounce(D)

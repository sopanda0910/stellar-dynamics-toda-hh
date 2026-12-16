"""Energy scan of the torus-mapping Chirikov test (docs/sections/torus_mapping_plan.md section 8).

For each HH energy E, steps 1-3 of scripts/torus_mapping.py (same functions, energy-dependent configuration) for
the loop-side 1/5 (K = (1,-4)) and 1/8 (K = (1,-7)) chains:
  1. toy grid of exact member tori around each chain; fitted torus maps on a 5 x 3 grid of J'; resonant torus J'_res
     (H' = E'', K.Omega' = 0); fitted map on J'_res;
  2. |h_K| of H on J'_res in the new angles theta' = theta_T + dS/dJ';
  3. island full width W = 8 sqrt(pi |h_K| / (omega |d rho/dA|)) on the energy shell, and the Chirikov parameter
     s = (W_1/5 + W_1/8) / 2 / (A_1/8 - A_1/5).
HH checks at each E (no theory of the tori):
  * HH's stable and unstable q-periodic orbits of each chain, by Newton on the q-th return map seeded at the
    extrema of the resonant term on the mapped torus; their distance from the mapped torus; their action
    difference Delta S = 4 |h_K| T_q gives HH's own |h_K|.
  * breakup of the last torus between the chains (hh_breakup, finer energy grid): orbits launched on p_y = 0
    from the loop orbit outwards; count regular (SALI), non-chain-locked tori encircling the loop orbit with
    1/8 < rho < 1/5.
Writes results/torus_mapping_scan.txt, results/torus_mapping_scan.pkl, results/torus_mapping_breakup.txt,
figures/10_torus_mapping/torus_mapping__{scan,hh_checks}.png
Usage: python scripts/torus_mapping_scan.py [E ...] [--pt] (default 0.105 0.110 0.115 0.120 0.125;
                                                         --pt: point-transformed toy, n1 <= 8)
       python scripts/torus_mapping_scan.py --breakup     (HH breakup scan only)
       python scripts/torus_mapping_scan.py --plot
"""
import pickle
import sys
from fractions import Fraction
from multiprocessing import Pool
from pathlib import Path

if "--k7" not in sys.argv:
    sys.argv.append("--k7")
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
import torus_mapping as tm  # noqa: E402
from todahh.potentials import phi_hh, force_hh  # noqa: E402

USE_PT = "--pt" in sys.argv        # canonical point transformation of the toy (scripts/point_transform.py), n1 <= 8
N1 = 8 if USE_PT else 14
# K, number of islands q, and rough full widths (HH area) at E = 0.105 and 0.125, used only to size the toy grids
CH = {"1/5": dict(K=(1, -4), q=5, W105=0.0332, W125=0.096), "1/8": dict(K=(1, -7), q=8, W105=0.0297, W125=0.067)}


# ------------------------------------------------------------------ configuration
def configure(E):
    """Point scripts/torus_mapping.py at HH energy E: its member (a, kappa) and the unit factors that follow."""
    from rows_k7 import member
    a, kap = member(E)
    tm.E_HH, tm.A_M, tm.KAP = E, a, kap
    tm.E2, tm.SC = E / kap, np.sqrt(kap) / a


def chain_guess(E, K):
    """(J1, J1 - J2) of the second-order resonance K.Omega_bar = 0 on the stored member tori at E (k1 <= 7)."""
    from resonances import load_rows_file
    from second_order import Grid2
    src = "structural_rows.pkl" if any(abs(E - x) < 1e-6 for x in (1 / 12, 0.105, 0.125)) else "dense_rows.pkl"
    R = load_rows_file(src)
    rs = [o for o in R if o["rows"] is not None and abs((o["E"] if "E" in o else o["key"][0]) - E) < 1e-6]
    g = Grid2(sorted(rs, key=lambda r: r["E_T"]))
    us = np.linspace(0.35, 0.96, 300)
    ET = np.array([g.ET_on(tm.E2, u, 2) for u in us])
    sK = np.array([np.array(K) @ g.freqs(e, u, 2) for e, u in zip(ET, us)])
    i = np.nonzero(np.sign(sK[:-1]) != np.sign(sK[1:]))[0][-1]
    f = sK[i] / (sK[i] - sK[i + 1]); u = us[i] + f * (us[i + 1] - us[i]); e = ET[i] + f * (ET[i + 1] - ET[i])
    J1, J2 = float(g.v("J1", e, u)), float(g.v("J2", e, u))
    return J1, J1 - J2


def ranges(E, name):
    """Empirical extents at energy E: the range of J1' - J2' fitted around the chain, the extra J1 - J2 the maps reach
    (they move off J' by dS/dtheta), and the half-range in J1. Only the cost and coverage of the toy grid depend on these."""
    c = CH[name]
    W = c["W105"] * (c["W125"] / c["W105"]) ** ((E - 0.105) / 0.02)       # expected full width (HH area)
    dBfit = max(0.0045, 0.5 * W / (2 * np.pi * tm.SC))                   # +- half-width in J1 - J2
    swing = 0.0075 * (E / 0.105) ** 2 + 0.002                            # J1 - J2 excursion on a mapped torus
    dA = 0.0105 * (E / 0.105) ** 2 + 0.005
    return dBfit, swing, dA


# ------------------------------------------------------------------ parallel workers
_TOY = None                # toy grid of this worker process (loaded once by _init, shared by its fits)


def _init(E, f, c=None):
    """Worker start-up: configure E, load the toy grid, and (with --pt) fold the point transformation c into H."""
    global _TOY
    configure(E)
    d = np.load(f)
    _TOY = tm.Toy(d["A"], d["S"], d["Z"])
    if c is not None:
        import point_transform as ptm
        tm.H_t, tm.gradH_t = ptm.pt_hamiltonian(np.asarray(c))


def _fit(args):
    """Fit one torus; the large arrays are dropped so that only the map parameters travel between processes."""
    Jp, K, n1 = args
    f = tm.fit_torus(_TOY, np.asarray(Jp), tm.mode_set(K, n1, 24))
    f.pop("Z"); f.pop("J")
    return f


def _toy_node(args):
    E, A, s = args
    configure(E)
    return tm.toy_node((A, s))


# ------------------------------------------------------------------ HH periodic orbits (member units)
def hh_qmap(z, q):
    """q-th return of HH's section map x = 0, p_x > 0 from z = (Y, P_Y) on the energy shell.
    Returns (z after q returns, elapsed time, int p.dq, the q section points)."""
    E2, a, kap = tm.E2, tm.A_M, tm.KAP

    def rhs(t, w):
        fx, fy = force_hh(w[0] / a, w[1] / a)
        return [w[2], w[3], fx / (a * kap), fy / (a * kap), w[2] ** 2 + w[3] ** 2]
    ev = lambda t, w: w[0]; ev.direction = 1
    k2 = 2 * (E2 - phi_hh(0, z[0] / a) / kap) - z[1] ** 2
    if k2 <= 0:
        raise ValueError
    s = solve_ivp(rhs, (0, 70 * q), [0, z[0], np.sqrt(k2), z[1], 0], method="DOP853", rtol=1e-12, atol=1e-13,
                  events=ev)
    keep = s.t_events[0] > 1e-6
    te, we = s.t_events[0][keep], s.y_events[0][keep]
    return we[q - 1][[1, 3]], te[q - 1], we[q - 1][4], we[:q][:, [1, 3]]


def hh_periodic(z, q):
    """Newton iteration for a q-periodic orbit of HH near z: solve M^q(z) = z with a finite-difference Jacobian.
    Returns the point, period T, action S = oint p.dq, trace of the monodromy matrix (|tr| < 2: stable), residual, points."""
    z = np.array(z, float)
    for _ in range(25):
        F = hh_qmap(z, q)[0] - z
        J = np.empty((2, 2))
        for j in range(2):
            d = np.zeros(2); d[j] = 1e-7
            J[:, j] = (hh_qmap(z + d, q)[0] - hh_qmap(z - d, q)[0]) / 2e-7
        if np.abs(F).max() < 1e-11:
            break
        z = z - np.linalg.solve(J - np.eye(2), F)
    _, T, S, pts = hh_qmap(z, q)
    return dict(z=z, T=T, S=S, tr=np.trace(J), res=np.abs(F).max(), pts=pts)


def seeds_from_torus(Z, resid, q):
    """Section points of the mapped torus where the resonant term is extremal: q minima and q maxima of H - <H>
    (trigonometric interpolation of z and of the residual on the theta_T grid)."""
    NG = tm.NG
    k = np.fft.fftfreq(NG, 1 / NG)
    Fz = np.fft.fft2(Z, axes=(1, 2)) / NG ** 2
    Fr = np.fft.fft2(resid) / NG ** 2
    pts, vals = [], []
    for t2 in 2 * np.pi * np.arange(192) / 192:
        cz = (Fz * np.exp(1j * k[None, None, :] * t2)).sum(2)
        cr = (Fr * np.exp(1j * k[None, :] * t2)).sum(1)
        f = lambda t1: (cz * np.exp(1j * k[None, :] * t1)).sum(1).real
        xs = np.array([f(t)[0] for t in tm.TH])
        for i in range(NG):
            if xs[i] < 0 <= xs[(i + 1) % NG]:
                a_, b_ = tm.TH[i], tm.TH[i] + 2 * np.pi / NG
                if f(a_)[0] * f(b_)[0] > 0:
                    continue
                t = brentq(lambda t1: f(t1)[0], a_, b_, xtol=1e-12)
                z = f(t)
                if z[2] > 0:
                    pts.append(z[[1, 3]]); vals.append((cr * np.exp(1j * k * t)).sum().real)
    pts, vals = np.array(pts), np.array(vals)
    c = pts.mean(0)
    o = np.argsort(np.arctan2(pts[:, 1] - c[1], pts[:, 0] - c[0])); pts, vals = pts[o], vals[o]
    lo = [i for i in range(len(vals)) if vals[i] < vals[i - 1] and vals[i] <= vals[(i + 1) % len(vals)]]
    hi = [i for i in range(len(vals)) if vals[i] > vals[i - 1] and vals[i] >= vals[(i + 1) % len(vals)]]
    return pts[lo], pts[hi], pts


# ------------------------------------------------------------------ one energy
def run_energy(E, pool_n=14):
    """Steps 1-3 and the HH checks for both chains at HH energy E. Returns {"1/5": {...}, "1/8": {...}, "s": s}."""
    configure(E)
    H0, G0 = tm.H_t, tm.gradH_t
    res = {}
    for name, c in CH.items():
        K = np.array(c["K"]); q = c["q"]
        J1c, Bc = chain_guess(E, K)
        dBfit, swing, dA = ranges(E, name)
        f = ROOT / "results" / f"torus_mapping_toy_{name.replace('/', '-')}_E{E:.4f}.npz"
        # --- toy grid: exact member tori, regular in (J1, sqrt(J1 - J2)), around the expected position of the chain
        if not f.exists():
            Bmin = max(Bc - dBfit - swing, 0.002)
            A = np.arange(J1c - dA, J1c + dA + 1e-9, 0.002)
            S = np.arange(np.sqrt(Bmin), np.sqrt(Bc + dBfit + swing) + 0.0074, 0.0074)
            with Pool(pool_n) as pool:
                outn = pool.map(_toy_node, [(E, a, s) for a in A for s in S], chunksize=1)
            np.savez(f, A=A, S=S, Z=np.array([o[0] for o in outn]).reshape(len(A), len(S), 4, tm.NG, tm.NG))
        d = np.load(f); toy = tm.Toy(d["A"], d["S"], d["Z"])
        tm.H_t, tm.gradH_t = H0, G0
        c_pt = None
        # --- optional canonical point transformation, fitted once per chain and then held fixed
        if USE_PT:
            import point_transform as ptm
            c_pt = ptm.fit_transformation(toy, (J1c, J1c - Bc), K, N1)
            tm.H_t, tm.gradH_t = ptm.pt_hamiltonian(c_pt, H0)
            print(f"E={E:.4f} {name}: point transformation (alpha, beta, lam, gam) = "
                  f"({', '.join(f'{x:+.4f}' for x in c_pt)})", flush=True)
        # --- step 1: 15 fitted tori around the chain -> H'(J') -> the resonant torus on the energy shell
        As = J1c + np.array([-0.003, 0.0, 0.003]); Bs = Bc + np.linspace(-dBfit, dBfit, 5)
        keys = [(A, B) for A in As for B in Bs]
        with Pool(min(6, len(keys)), initializer=_init, initargs=(E, str(f), c_pt)) as pool:   # ~1 GB per worker
            fl = pool.map(_fit, [((A, A - B), K, N1) for (A, B) in keys], chunksize=1)
        fits = dict(zip(keys, fl))
        Hf, gf, Hess = tm.Hq_model(fits)

        def J_on_shell(B):
            """The torus with H'(J') = E'' and J1' - J2' = B."""
            A = brentq(lambda A: Hf(np.array([A, A - B])) - tm.E2, As[0] - 0.03, As[-1] + 0.03)
            return np.array([A, A - B])

        def rho(B):
            """Section rotation number about the loop orbit, Omega2' / (Omega1' + Omega2')."""
            Om = gf(J_on_shell(B))
            return Om[1] / Om.sum()
        Bres = brentq(lambda B: K @ gf(J_on_shell(B)), Bs[0], Bs[-1])
        Jres = J_on_shell(Bres)
        N = tm.mode_set(K, N1, 24)
        fr = tm.fit_torus(toy, Jres, N)
        # step 2: h_K in the new angles
        d1, d2, _ = tm.param_derivs(fits, Jres)
        coeff, det, dth, fe = tm.new_angle_coeffs(toy, Jres, N, fr["p"], d1, d2)
        hK = abs(coeff(K))
        # step 3: width on the energy shell
        drho = (rho(Bres + 1e-5) - rho(Bres - 1e-5)) / 2e-5 / (2 * np.pi)
        w = gf(Jres).sum()
        W = 2 * 4 * np.sqrt(np.pi * hK / (w * abs(drho))) * tm.SC
        A_c = 2 * np.pi * Bres * tm.SC
        # --- check against HH: its periodic orbits, Newton-seeded from the mapped torus
        Zimg = fr["Z"]
        if c_pt is not None:
            import point_transform as ptm
            Zimg = ptm.transform(fr["Z"], c_pt)
        lo, hi, P = seeds_from_torus(Zimg, fr["resid"], q)
        G = K @ Hess @ K
        se, sh = (lo, hi) if G > 0 else (hi, lo)                 # elliptic where the resonant term is lowest if G > 0
        hh = {}
        for lab, sd in (("elliptic", list(se[:3]) + list(sh[:3])), ("hyperbolic", list(sh[:3]) + list(se[:3]))):
            best = None                     # the stability test decides; the G-based guess only orders the seeds
            for z0 in sd:
                try:
                    o = hh_periodic(z0, q)
                except (ValueError, np.linalg.LinAlgError, IndexError):
                    continue
                ok = o["res"] < 1e-9 and ((abs(o["tr"]) < 2) == (lab == "elliptic"))
                if ok and np.min(np.hypot(*(o["pts"] - z0).T)) < 0.05:
                    best = o; break
            hh[lab] = best
        if hh["elliptic"] and hh["hyperbolic"]:
            dS = abs(hh["hyperbolic"]["S"] - hh["elliptic"]["S"])
            h_hh = dS / (4 * 0.5 * (hh["hyperbolic"]["T"] + hh["elliptic"]["T"]))
            dist = {k: tm.curve_distance(P, v["pts"]).mean() for k, v in hh.items()}
        else:
            h_hh, dist = np.nan, {}
        res[name] = dict(Jres=Jres, A_c=A_c, hK=hK, h_hh=h_hh, W=W, drho=drho / tm.SC, w=w, rms=fr["rms"] / tm.E2,
                         nout=fr["nout"], dist=dist, radius=np.sqrt(np.mean(((P - P.mean(0)) ** 2).sum(1))),
                         hh_found={k: v is not None for k, v in hh.items()}, pt=c_pt, n1=N1)
        print(f"E={E:.4f} {name}: A_c {A_c:.4f}  rms/E {fr['rms'] / tm.E2:.1e} (outside {fr['nout']})  |h_K| {hK:.4e}  "
              f"HH {h_hh:.4e} (ratio {hK / h_hh:.4f})  d rho/dA {drho / tm.SC:+.4f}  W {W:.4f}  "
              f"HH orbits found {res[name]['hh_found']}  distances {', '.join(f'{k} {v:.1e}' for k, v in dist.items())}",
              flush=True)
    tm.H_t, tm.gradH_t = H0, G0
    a, b = res["1/5"], res["1/8"]
    s = (a["W"] + b["W"]) / 2 / (b["A_c"] - a["A_c"])
    res["s"] = s
    print(f"E={E:.4f}: Chirikov s(1/5, 1/8) = {s:.3f}", flush=True)
    return res


# ------------------------------------------------------------------ HH breakup
def hh_breakup(Es=np.arange(0.105, 0.12501, 0.0025), n=400, t_run=3000.0):
    """Where does HH's last torus between the 1/5 and 1/8 chains break? Direct orbit integration, no theory.

    At each E, n orbits start on p_y = 0 between the edge of the section and the loop orbit. An orbit counts as a separating
    torus if it (i) stays regular (min SALI > 1e-6 by t_run), (ii) encircles the loop orbit, (iii) is not locked in an
    island chain (its rotation number is not within 2e-5 of a fraction with denominator <= 60), and (iv) has
    1/8 < rho < 1/5. Finite sampling and finite time: a very thin surviving layer of tori could be missed."""
    from todahh import fastint
    from resonant_reference import birkhoff_rho
    fam = np.loadtxt(ROOT / "results" / "periodic_families_hh.txt")
    lines = []
    for E in Es:
        yc = float(np.interp(E, fam[fam[:, 0] == 0][:, 1], fam[fam[:, 0] == 0][:, 2]))      # loop orbit on p_y = 0
        ylo = brentq(lambda y: phi_hh(0, y) - E, -1, 0)
        ys = np.linspace(ylo, yc, n + 2)[1:-1]
        w0 = np.array([[0, y, np.sqrt(2 * (E - phi_hh(0, y))), 0] for y in ys])
        fastint.R_ESCAPE = 2.0
        # k, t, y, py: orbit index, time and section point of every crossing, sorted by orbit then time
        r = fastint.run(w0, t_run, pot="hh", tangent=True, record_sos=True)
        k, t, y, py = r["sos"]; o = np.lexsort((t, k)); k, y, py = k[o], y[o], py[o]
        sep, reg_rho = 0, []
        for i in range(n):
            s = k == i
            if s.sum() < 200 or not (r["sali_min"][i] > 1e-6):
                continue
            ang = np.unwrap(np.arctan2(py[s], y[s] - yc))
            if abs(ang[-1] - ang[0]) / (2 * np.pi * s.sum()) < 0.004:
                continue                                       # does not encircle the loop orbit
            rho = abs(birkhoff_rho(np.arctan2(py[s], y[s] - yc)))
            if abs(Fraction(rho).limit_denominator(60) - rho) < 2e-5:
                continue                                       # chain-locked
            reg_rho.append(rho)
            if 1 / 8 < rho < 1 / 5:
                sep += 1
        chaotic = np.mean(~(r["sali_min"] > 1e-6))
        lines.append(f"E={E:.4f}: regular non-locked tori encircling the loop orbit with 1/8 < rho < 1/5: {sep:3d}  "
                     f"(of {n} launched from the loop orbit to the boundary; chaotic fraction of launches {chaotic:.2f})")
        print(lines[-1], flush=True)
    (ROOT / "results" / "torus_mapping_breakup.txt").write_text("\n".join(lines) + "\n")


def plot():
    """Two figures from the saved results. torus_mapping__scan.png: the islands growing towards each other, s(E), and the
    tori HH has left. torus_mapping__hh_checks.png: the mapped tori's pendulum against HH's periodic orbits."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import re
    from todahh import plotstyle as ps
    ps.use()
    D = pickle.loads((ROOT / "results" / "torus_mapping_scan.pkl").read_bytes())
    Es = np.array(sorted(D))
    B = [(float(m.group(1)), int(m.group(2))) for m in
         re.finditer(r"E=([\d.]+): .*?: +(\d+)", (ROOT / "results" / "torus_mapping_breakup.txt").read_text())]
    # HH's breakup is bracketed by the last energy with separating tori and the first one without
    br = (max(E for E, n in B if n > 0), min(E for E, n in B if n == 0))
    COL = {"1/5": "C0", "1/8": "C3"}

    # ---- figure 1: the criterion
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.9), layout="constrained")
    for a in ax:
        a.axvspan(*br, color="0.5", alpha=0.25, lw=0, label="HH's last separating torus breaks here")
        a.set_xlabel("HH energy E")
    a = ax[0]
    for name, col in COL.items():
        A = np.array([D[E][name]["A_c"] for E in Es]); W = np.array([D[E][name]["W"] for E in Es])
        a.fill_between(Es, A - W / 2, A + W / 2, color=col, alpha=0.3, label=f"{name} island chain, full width W")
        a.plot(Es, A, "o-", color=col, lw=1.2, ms=4)
    a.set(ylabel="section area enclosed about the loop orbit (HH units)", ylim=(0, 0.36),
          title="(a) Islands from the mapped tori\n(line: resonant torus; bands touch when s = 1)")
    a.legend(fontsize=8.5, loc="upper left")
    a = ax[1]
    a.plot(Es, [D[E]["s"] for E in Es], "o-", color="C2", label="s(1/5, 1/8) from the mapped tori")
    for y, lab in ((2 / 3, "s = 2/3 (empirical threshold)"), (1, "s = 1 (islands touch)")):
        a.axhline(y, color="0.3", lw=0.9, ls="--"); a.text(Es[0], y + 0.012, lab, fontsize=9, color="0.25")
    a.set(ylabel="Chirikov parameter s = (W₁ + W₂) / 2 / separation", ylim=(0.2, 1.1), title="(b) Overlap of the two chains")
    a.legend(fontsize=8.5, loc="lower right")
    a = ax[2]
    a.plot(*zip(*B), "ks-", ms=5, label="HH (numerical orbits)")
    a.set(ylabel="separating tori found, out of 400 orbits launched",
          title="(c) HH tori left between the chains\n(regular, unlocked, 1/8 < ρ < 1/5)")
    a.legend(fontsize=8.5)
    fig.suptitle("Chirikov's criterion for the 1/5 and 1/8 chains of Hénon–Heiles (section x = 0, p_x > 0)", fontsize=11.5)
    fig.savefig(ps.figpath("torus_mapping__scan.png"))

    # ---- figure 2: checks against HH's periodic orbits
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.8), layout="constrained")
    a = ax[0]
    for name, col in COL.items():
        a.plot(Es, [D[E][name]["hK"] / D[E][name]["h_hh"] for E in Es], "o-", color=col, label=f"{name} chain")
    a.axhline(1, color="k", lw=1)
    a.set(xlabel="HH energy E", ylabel="|h_K| of mapped torus / |h_K| from HH's ΔS = 4|h_K|T_q", ylim=(0.95, 1.03),
          title="(a) Resonance amplitude")
    a.legend(fontsize=9)
    a = ax[1]
    rows = [l.split() for l in (ROOT / "results" / "pendulum_stability_check.txt").read_text().splitlines()[2:]]
    for name, col in COL.items():
        r = [x for x in rows if x[1] == name]
        a.plot([float(x[0]) for x in r], [float(x[2]) for x in r], "-", color=col, lw=2, label=f"{name}: pendulum on mapped torus")
        st = [(float(x[0]), float(x[3])) for x in r if x[3] != "unst."]
        a.plot(*zip(*st), "o", color=col, mfc="none", ms=8, label=f"{name}: HH stable orbit, arccos(Tr/2)")
        a.plot([float(x[0]) for x in r], [float(x[4]) for x in r], "x", color=col, ms=8, mew=2,
               label=f"{name}: HH unstable orbit, arccosh(Tr/2)")
    a.set(xlabel="HH energy E", ylabel="ν T_q  (radians per q section returns)",
          title="(b) Libration / escape rate at the island centre / X point")
    a.legend(fontsize=8)
    fig.suptitle("The pendulum built on the mapped tori against HH's own q-periodic orbits (numerical)", fontsize=11.5)
    fig.savefig(ps.figpath("torus_mapping__hh_checks.png"))


def write_summary(D):
    """results/torus_mapping_scan.txt from the pkl. 'HH' is HH's barrier from the periodic orbits the scan found,
    or, marked [cont], from scripts/hh_chain_continuation.py where the scan's own orbit search failed."""
    L = []
    for E in sorted(D):
        for name in CH:
            r = D[E][name]
            src = " [cont]" if r.get("h_hh_src") == "continuation" else ""
            how = f"point transformation + n1 <= {r.get('n1', 14)}" if r.get("pt") is not None else "n1 <= 14, no PT"
            L.append(f"E={E:.4f} {name}: A_c {r['A_c']:.4f}  |h_K| {r['hK']:.4e}  HH {r['h_hh']:.4e}{src}  "
                     f"ratio {r['hK'] / r['h_hh']:.4f}  d rho/dA {r['drho']:+.4f}  full width {r['W']:.4f}  "
                     f"fit rms/E {r['rms']:.1e} ({how}; {r.get('nout', 0)} grid points extrapolated)  "
                     "HH orbits' distance from mapped torus "
                     + (", ".join(f"{k} {v:.1e}" for k, v in r["dist"].items()) or "-") + f" (radius {r['radius']:.3f})")
        L.append(f"E={E:.4f}: Chirikov s(1/5, 1/8) = {D[E]['s']:.3f}")
    (ROOT / "results" / "torus_mapping_scan.txt").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    if "--plot" in sys.argv:
        write_summary(pickle.loads((ROOT / "results" / "torus_mapping_scan.pkl").read_bytes()))
        plot()
    elif "--breakup" in sys.argv:
        hh_breakup()
    else:
        Es = [float(x) for x in sys.argv[1:] if x[0].isdigit()] or [0.105, 0.110, 0.115, 0.120, 0.125]
        f = ROOT / "results" / "torus_mapping_scan.pkl"
        D = pickle.loads(f.read_bytes()) if f.exists() else {}
        for E in Es:
            D[round(E, 4)] = run_energy(E)
            f.write_bytes(pickle.dumps(D))
        write_summary(D)

"""Canonical point transformation of the toy tori before the generating function (Kaasalainen & Binney 1994),
tested on the 1/5 resonant torus at E = 0.105 (docs/sections/torus_mapping_plan.md section 7).

Toy phase-space point (Q, P) (member units, a Toda torus from todahh.toda_aa) -> (q, p):
    Q = R (cos Phi, sin Phi),
    r   = R (1 + alpha R^2 + beta R^4 + lam R sin 3Phi),      phi = Phi + gam R^2 cos 3Phi,
    q   = r (cos phi, sin phi),        p = (dq/dQ)^{-T} P          (canonical: angle-action variables carry over).
Allowed terms follow the symmetry shared by Phi_HH and Phi_T, x -> -x (phi -> pi - phi): sin 3phi in r, cos 3phi in
the angle shift. alpha, beta absorb the central (quartic and higher) difference, lam and gam a 3-fold distortion.
The image torus is PT(toy(theta_T, J_T(theta_T))) with J_T from the generating function as in torus_mapping.py; the
point-transformation parameters are fitted together with the s_n, c_n (Levenberg-Marquardt; analytic Jacobian for the
s_n, c_n through d(H o PT)/d(Q, P), central differences for the 4 parameters).

Test: rms(H - <H>) and |h_K| (toy angles) on the 1/5 resonant torus J'_res of step 1 for mode sets n1 <= 4..14,
with and without the transformation. Writes results/point_transform_test.txt
Usage: python scripts/point_transform.py            (mode-set test)
       python scripts/point_transform.py check      (steps 1-3 at E = 0.105 with the transformation -> point_transform_check.txt)

Parameter vector of the joint fit: p = [H', s_1 ... s_M, c_1 ... c_M, alpha, beta, lam, gam].
"""
import pickle
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
import torus_mapping as tm  # noqa: E402

NPT = 4                        # number of point-transformation parameters


def transform(Z, c):
    """(Q, P) -> (q, p) for parameters c = (alpha, beta, lam, gam). Z shape (4, ...)."""
    al, be, la, ga = c
    X, Y, PX, PY = Z
    R = np.hypot(X, Y); Ph = np.arctan2(Y, X)
    s3, c3 = np.sin(3 * Ph), np.cos(3 * Ph)
    r = R * (1 + al * R ** 2 + be * R ** 4 + la * R * s3)
    ph = Ph + ga * R ** 2 * c3
    dr_dR = 1 + 3 * al * R ** 2 + 5 * be * R ** 4 + 2 * la * R * s3
    dr_dP = 3 * la * R ** 2 * c3
    dp_dR = 2 * ga * R * c3
    dp_dP = 1 - 3 * ga * R ** 2 * s3
    cp, sp = np.cos(ph), np.sin(ph)
    # d(x,y)/d(r,phi) . d(r,phi)/d(R,Phi) . d(R,Phi)/d(X,Y)
    A = np.array([[cp, -r * sp], [sp, r * cp]])
    B = np.array([[dr_dR, dr_dP], [dp_dR, dp_dP]])
    C = np.array([[X / R, Y / R], [-Y / R ** 2, X / R ** 2]])
    M = np.einsum("ij...,jk...->ik...", np.einsum("ij...,jk...->ik...", A, B), C)      # dq/dQ, (2, 2, ...)
    det = M[0, 0] * M[1, 1] - M[0, 1] * M[1, 0]
    # p = M^{-T} P
    px = (M[1, 1] * PX - M[1, 0] * PY) / det
    py = (-M[0, 1] * PX + M[0, 0] * PY) / det
    return np.array([r * cp, r * sp, px, py])


def H_pt(Z, c):
    """HH evaluated at the transformed points, H(PT(Z; c))."""
    return tm.H_t(transform(Z, c))


def pt_hamiltonian(c, H0=None):
    """H o PT and its gradient in the toy coordinates (central differences), for a fixed transformation c.
    Install as tm.H_t, tm.gradH_t to run the torus-mapping functions on the transformed toy."""
    H0 = tm.H_t if H0 is None else H0

    def Hc(Z):
        return H0(transform(Z, c))

    def Gc(Z):
        g = np.empty_like(Z)
        for i in range(4):
            h = 1e-7 * max(1.0, np.abs(Z[i]).max()); dz = np.zeros_like(Z); dz[i] = h
            g[i] = (Hc(Z + dz) - Hc(Z - dz)) / (2 * h)
        return g
    return Hc, Gc


def fit_transformation(toy, Jp, K, n1=8):
    """Fit the point transformation (with the generating function) on torus Jp; beta zeroed if poorly determined."""
    c = fit_pt(toy, np.asarray(Jp), tm.mode_set(K, n1, 24), use_pt=True)["pt"]
    if abs(c[1]) > 0.05:
        c[1] = 0.0
    return c


def fit_pt(toy, Jp, N, use_pt=True, maxfev=80):
    """As torus_mapping.fit_torus, with the 4 transformation parameters fitted together with the s_n, c_n."""
    M = len(N)
    ph = np.tensordot(N[:, 0], tm.T1, 0) + np.tensordot(N[:, 1], tm.T2, 0)
    C, Sn = np.cos(ph), np.sin(ph)

    def actions(p):
        s, c = p[1:M + 1], p[M + 1:2 * M + 1]
        J1 = Jp[0] + np.tensordot(N[:, 0] * s, C, 1) - np.tensordot(N[:, 0] * c, Sn, 1)
        J2 = Jp[1] + np.tensordot(N[:, 1] * s, C, 1) - np.tensordot(N[:, 1] * c, Sn, 1)
        return J1, J2

    def cpt(p):
        return p[2 * M + 1:] if use_pt else np.zeros(NPT)

    def res(p):
        Z, *_ = toy(*actions(p))
        return (H_pt(Z, cpt(p)) - p[0]).ravel()

    def jac(p):
        Z, dZ1, dZ2, _ = toy(*actions(p))
        c = cpt(p)
        g = np.empty_like(Z)                                          # d(H o PT)/d(Q, P), central differences
        for i in range(4):
            h = 1e-7 * max(1.0, np.abs(Z[i]).max())
            dz = np.zeros_like(Z); dz[i] = h
            g[i] = (H_pt(Z + dz, c) - H_pt(Z - dz, c)) / (2 * h)
        h1, h2 = (g * dZ1).sum(0), (g * dZ2).sum(0)
        hn = h1[None] * N[:, 0, None, None] + h2[None] * N[:, 1, None, None]
        cols = [-np.ones((1, tm.NG, tm.NG)), hn * C, -hn * Sn]
        if use_pt:
            dc = []
            for j in range(NPT):
                e = np.zeros(NPT); e[j] = 1e-6
                dc.append((H_pt(Z, c + e) - H_pt(Z, c - e)) / 2e-6)
            cols.append(np.array(dc))
        return np.concatenate(cols).reshape(len(p), -1).T

    s0, c0 = tm.first_order_guess(Jp, N)
    p0 = np.concatenate([[tm.E2], s0, c0, np.zeros(NPT if use_pt else 0)])
    r = least_squares(res, p0, jac=jac, method="lm", max_nfev=maxfev, xtol=1e-14, ftol=1e-14)
    resid = r.fun.reshape(tm.NG, tm.NG)
    hK = abs(np.mean(resid * np.exp(-1j * (1 * tm.T1 - 4 * tm.T2))))
    return dict(rms=np.sqrt(np.mean(r.fun ** 2)), hK=hK, pt=r.x[2 * M + 1:] if use_pt else None, nfev=r.nfev,
                nparam=len(p0))


def main():
    S1 = pickle.loads((ROOT / "results" / "torus_mapping_step1.pkl").read_bytes())
    d = np.load(ROOT / "results" / "torus_mapping_toy_1-5.npz")
    toy = tm.Toy(d["A"], d["S"], d["Z"])
    Jres = S1["1/5"]["Jres"]
    K = (1, -4)
    floor = None
    lines = [f"1/5 resonant torus J'_res = ({Jres[0]:.6f}, {Jres[1]:.6f}), HH energy E = {tm.E_HH}; rms(H - <H>)/E and "
             f"|h_K| (toy angles) of the fitted map, with and without the point transformation"]
    # identity check: the transformation with zero parameters is the identity
    Zt = toy(np.full((tm.NG, tm.NG), Jres[0]), np.full((tm.NG, tm.NG), Jres[1]))[0]
    lines.append(f"  identity check: max |PT(z; 0) - z| = {np.abs(transform(Zt, np.zeros(NPT)) - Zt).max():.1e}")
    for n1 in (2, 4, 6, 8, 10, 14):
        N = tm.mode_set(K, n1, 24)
        for use in (False, True):
            f = fit_pt(toy, Jres, N, use_pt=use)
            if n1 == 14 and not use:
                floor = f
            lines.append(f"  n1 <= {n1:2d} ({len(N):3d} modes) {'with PT   ' if use else 'without PT'}: rms/E {f['rms'] / tm.E2:.2e}  "
                         f"|h_K| {f['hK']:.4e}  (nfev {f['nfev']})" + (f"  PT (alpha, beta, lam, gam) = "
                         f"({', '.join(f'{x:+.4f}' for x in f['pt'])})" if use else ""))
            print(lines[-1], flush=True)
    lines.append(f"  reference (n1 <= 14, no PT): rms/E {floor['rms'] / tm.E2:.2e}; resonant-term floor "
                 f"sqrt(2) |h_K| / E = {np.sqrt(2) * floor['hK'] / tm.E2:.2e}")
    (ROOT / "results" / "point_transform_test.txt").write_text("\n".join(lines) + "\n")
    print(lines[-1])


def check(n1=8):
    """Steps 1-3 at E = 0.105 with the point transformation (fitted on J'_res, then held fixed) and n1 <= n1:
    |h_K| in the new angles vs HH's barrier, the island width, and the HH orbits' distance from the image torus.
    The fixed transformation is folded into the Hamiltonian the torus-mapping code sees (tm.H_t, tm.gradH_t), so
    the tested step 1-3 functions run unchanged; the transformation is canonical, so the actions are unchanged."""
    from scipy.optimize import brentq
    S1 = pickle.loads((ROOT / "results" / "torus_mapping_step1.pkl").read_bytes())
    S2 = pickle.loads((ROOT / "results" / "torus_mapping_step2.pkl").read_bytes())
    S3 = pickle.loads((ROOT / "results" / "torus_mapping_step3.pkl").read_bytes())
    H0, G0 = tm.H_t, tm.gradH_t
    lines = [f"Point transformation + n1 <= {n1} vs no transformation + n1 <= 14, HH energy E = {tm.E_HH}"]
    for name in ("1/5", "1/8"):
        tm.H_t, tm.gradH_t = H0, G0
        K = np.array(tm.CHAINS[name]["K"])
        d = np.load(ROOT / "results" / f"torus_mapping_toy_{name.replace('/', '-')}.npz")
        toy = tm.Toy(d["A"], d["S"], d["Z"])
        J0 = S1[name]["Jres"]
        N = tm.mode_set(K, n1, 24)
        c = fit_pt(toy, J0, N, use_pt=True)["pt"]
        c[1] = 0.0 if abs(c[1]) > 0.05 else c[1]                     # beta is poorly determined; keep it small

        def Hc(Z, c=c):
            return H0(transform(Z, c))

        def Gc(Z, c=c):
            g = np.empty_like(Z)
            for i in range(4):
                h = 1e-7 * max(1.0, np.abs(Z[i]).max()); dz = np.zeros_like(Z); dz[i] = h
                g[i] = (Hc(Z + dz) - Hc(Z - dz)) / (2 * h)
            return g
        tm.H_t, tm.gradH_t = Hc, Gc
        B0 = J0[0] - J0[1]
        As = J0[0] + np.array([-0.003, 0.0, 0.003]); Bs = B0 + np.linspace(-0.0045, 0.0045, 5)
        fits = {(A, B): tm.fit_torus(toy, np.array([A, A - B]), N) for A in As for B in Bs}
        Hf, gf, Hess = tm.Hq_model(fits)
        J_on_shell = lambda B: (lambda A: np.array([A, A - B]))(
            brentq(lambda A: Hf(np.array([A, A - B])) - tm.E2, As[0] - 0.03, As[-1] + 0.03))
        Bres = brentq(lambda B: K @ gf(J_on_shell(B)), Bs[0], Bs[-1])
        Jres = J_on_shell(Bres)
        fr = tm.fit_torus(toy, Jres, N)
        d1, d2, _ = tm.param_derivs(fits, Jres)
        coeff, *_ = tm.new_angle_coeffs(toy, Jres, N, fr["p"], d1, d2)
        hK = abs(coeff(K))
        rho = lambda B: (lambda Om: Om[1] / Om.sum())(gf(J_on_shell(B)))
        drho = (rho(Bres + 1e-5) - rho(Bres - 1e-5)) / 2e-5 / (2 * np.pi)
        W = 2 * 4 * np.sqrt(np.pi * hK / (gf(Jres).sum() * abs(drho))) * tm.SC
        P = tm.section_curve(transform(fr["Z"], c))
        hh = S1[name]["hh"]
        dist = {k: tm.curve_distance(P, v).mean() for k, v in hh.items()}
        h_hh = S2[name]["pt"]["hh"]
        lines += [f"== {name}: point transformation (alpha, beta, lam, gam) = ({', '.join(f'{x:+.4f}' for x in c)}); "
                  f"{len(N)} modes (no transformation: {len(tm.mode_set(K))})",
                  f"  J'_res = ({Jres[0]:.6f}, {Jres[1]:.6f})  [no transformation ({J0[0]:.6f}, {J0[1]:.6f})];  "
                  f"rms(H - <H>)/E {fr['rms'] / tm.E2:.2e}",
                  f"  |h_K| new angles {hK:.4e};  HH barrier {h_hh:.4e};  ratio {hK / h_hh:.4f}  "
                  f"[no transformation: {abs(S2[name]['hK'][1]) / h_hh:.4f}]",
                  f"  full island width {W:.4f}  [no transformation {S3[name]['W']:.4f}];  d rho/dA {drho / tm.SC:+.4f}",
                  f"  HH orbits' mean distance from the image torus: " + ", ".join(f"{k} {v:.1e}" for k, v in dist.items())]
        print("\n".join(lines[-5:]), flush=True)
    tm.H_t, tm.gradH_t = H0, G0
    (ROOT / "results" / "point_transform_check.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    if "check" in sys.argv:
        check()
    else:
        main()

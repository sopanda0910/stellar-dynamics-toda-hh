"""Torus mapping (non-perturbative) with the Toda member as toy: step 1 of docs/sections/torus_mapping_plan.md.

Units: member units throughout (X = a x, P = p / sqrt(kappa)). There the toy is plain Toda (todahh.toda_aa.TodaAA())
and the target is HH: H = P^2/2 + Phi_HH(X/a)/kappa at energy E'' = E/kappa (E = 0.105, a, kappa from
results/toda_family_fit.txt). Section areas are reported in HH units (x sqrt(kappa)/a).

Generating function (McGill & Binney 1990; Kaasalainen & Binney 1994):
    S(theta_T, J') = theta_T.J' + sum_{n in N} [ s_n sin(n.theta_T) + c_n cos(n.theta_T) ],
    J_T(theta_T) = J' + sum_n n [ s_n cos(n.theta_T) - c_n sin(n.theta_T) ],
and the image torus is z(theta_T) = toy(theta_T, J_T(theta_T)). The s_n, c_n are fitted (Levenberg-Marquardt,
analytic Jacobian) to make H constant on the image, on a 64 x 64 grid of toy angles. N: half-plane, n1 <= 14,
|n2| <= 24, HH's selection rule n1 + n2 = 0 mod 3, and WITHOUT the chain's resonant vector K and its multiples, so the
fitted torus threads the chain instead of resolving it. Initial guess: first-order theory.

Toy tori: exact TodaAA tori on a grid regular in (J1, s = sqrt(J1 - J2)) (tori near the loop orbit vary like the
square root of J1 - J2), each sampled on the 64 x 64 angle grid; z(theta_T, J) between nodes by local cubic
Lagrange interpolation in (J1, s) at fixed theta_T (no angle interpolation). Cached in
results/torus_mapping_toy_<chain>.npz.

Step 1 (this script):
  * fit tori on a 5 x 3 grid of J' around each chain, H'(J') = fitted energy; quadratic fit gives Omega' = dH'/dJ'
    and the resonant torus J'_res: H'(J'_res) = E'', K.Omega'(J'_res) = 0;
  * checks: toy interpolation error; fit residual vs the unmapped and first-order tori; the residual's dominant
    harmonic (must be K); and the distance of HH's stable and unstable periodic orbits of the chain
    (results/chain_barrier.txt) from the image torus's section curve x = 0, p_x > 0.
Writes results/torus_mapping_step1.txt, results/torus_mapping_step1.pkl, figures/10_torus_mapping/torus_mapping__step1.png

Step 2 (step2): |h_K| = Fourier coefficient of H on the step-1 resonant torus in the NEW angles theta' = theta_T + dS/dJ'.
Step 3 (step3): twist d rho/dA from H'(J'), island width from |h_K| and the twist, Chirikov parameter s(1/5, 1/8).

Names used throughout the file
  Jp, Jres   new actions J' = (J1', J2'); Jres is the resonant torus J'_res
  A, B       grid coordinates A = J1', B = J1' - J2' (2 pi B is the section area enclosed by a loop-side torus)
  N          integer array (M, 2): the M Fourier vectors n of the generating function
  p          fit parameters [H', s_1 ... s_M, c_1 ... c_M]
  Z          phase-space points (X, Y, P_X, P_Y) on the angle grid, shape (4, NG, NG)
  K, q       resonant vector of the chain (1, 1 - q) and its number of islands q
  SC         factor member area -> HH area; KAP, A_M the member's kappa and a

Usage: python scripts/torus_mapping.py [--plot]          step 1 (--plot: redraw the figure from the saved results)
       python scripts/torus_mapping.py step2 [--plot]
       python scripts/torus_mapping.py step3 [--plot]
Derivations of every formula: r_updates/DERIVATIONS.md
"""
import pickle
import re
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, least_squares

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from todahh.toda_aa import TodaAA  # noqa: E402
from todahh.potentials import phi_hh, force_hh  # noqa: E402

# ------------------------------------------------------------------ configuration (E = 0.105; the scan overrides these)
E_HH = 0.105                                     # HH energy
# rows of toda_family_fit.txt: E, a, kappa, ... (the member kappa Phi_T(a x) fitted to HH at each E)
FIT = {round(r[0], 5): r for r in np.loadtxt(ROOT / "results" / "toda_family_fit.txt")}
A_M, KAP = FIT[round(E_HH, 5)][1], FIT[round(E_HH, 5)][2]
E2 = E_HH / KAP                                  # the same energy in member units
SC = np.sqrt(KAP) / A_M                          # member area -> HH area
NG = 64                                          # angle grid: NG x NG points per torus
TH = 2 * np.pi * np.arange(NG) / NG
T1, T2 = np.meshgrid(TH, TH, indexing="ij")
TOY = TodaAA()                                   # in member units the toy is plain Toda (a = kappa = 1)
# chain: K, rough location (J1, J1 - J2) from second-order theory, toy-grid half-ranges
CHAINS = {"1/5": dict(K=(1, -4), q=5, J1=0.1810, B=0.0177, dA=0.016, dB=(0.0117, 0.0125)),
          "1/8": dict(K=(1, -7), q=8, J1=0.1842, B=0.0453, dA=0.016, dB=(0.0190, 0.0190))}


# ------------------------------------------------------------------ target Hamiltonian (member units)
def H_t(Z):
    """Target Hamiltonian: HH in member units, H = P^2/2 + Phi_HH(X/a)/kappa, at the points Z."""
    return 0.5 * (Z[2] ** 2 + Z[3] ** 2) + phi_hh(Z[0] / A_M, Z[1] / A_M) / KAP


def gradH_t(Z):
    """Gradient of H_t with respect to (X, Y, P_X, P_Y); force_hh returns -grad Phi_HH."""
    fx, fy = force_hh(Z[0] / A_M, Z[1] / A_M)
    return np.array([-fx / (A_M * KAP), -fy / (A_M * KAP), Z[2], Z[3]])


# ------------------------------------------------------------------ toy grid
def toy_node(args):
    """One exact toy torus at (J1, s = sqrt(J1 - J2)), sampled on the angle grid. Returns (points, actions)."""
    A, s = args
    J = np.array([A, A - s * s])
    T, m = TOY.torus_EI(*TOY.EI_of_J(J))
    assert not m                                  # m = mirrored (u < 0); the loop-side chains all have u > 0
    return T.grid(NG), T.J


def toy_grid(name, pool):
    """Grid of exact toy tori covering the actions that the maps around chain `name` need (cached on disk)."""
    f = ROOT / "results" / f"torus_mapping_toy_{name.replace('/', '-')}.npz"
    if f.exists():
        d = np.load(f)
        return d["A"], d["S"], d["Z"]
    c = CHAINS[name]
    A = np.arange(c["J1"] - c["dA"], c["J1"] + c["dA"] + 1e-9, 0.002)
    S = np.linspace(np.sqrt(c["B"] - c["dB"][0]), np.sqrt(c["B"] + c["dB"][1]), 14)
    out = pool.map(toy_node, [(a, s) for a in A for s in S], chunksize=1)
    Z = np.array([o[0] for o in out]).reshape(len(A), len(S), 4, NG, NG)
    Jerr = max(np.abs(o[1] - np.array([a, a - s * s])).max() for o, (a, s) in zip(out, [(a, s) for a in A for s in S]))
    print(f"toy grid {name}: {len(A)} x {len(S)} tori, max |J - J_node| {Jerr:.1e}", flush=True)
    np.savez(f, A=A, S=S, Z=Z)
    return A, S, Z


def lagrange(q, x0, h, n):
    """Local cubic Lagrange weights and derivatives on the uniform grid x0 + i h (i < n).

    Returns the first node i0 of the 4-point stencil, the 4 weights, their derivatives, and a flag. The flag marks points
    in the first or last grid cell, where the stencil is one-sided, as well as points beyond the grid (extrapolation)."""
    u = (q - x0) / h
    i0 = np.clip(np.floor(u).astype(int) - 1, 0, n - 4)
    t = u - i0
    w = np.stack([-(t - 1) * (t - 2) * (t - 3) / 6, t * (t - 2) * (t - 3) / 2,
                  -t * (t - 1) * (t - 3) / 2, t * (t - 1) * (t - 2) / 6], -1)
    dw = np.stack([-((t - 2) * (t - 3) + (t - 1) * (t - 3) + (t - 1) * (t - 2)) / 6,
                   ((t - 2) * (t - 3) + t * (t - 3) + t * (t - 2)) / 2,
                   -((t - 1) * (t - 3) + t * (t - 3) + t * (t - 1)) / 2,
                   ((t - 1) * (t - 2) + t * (t - 2) + t * (t - 1)) / 6], -1) / h
    out_of_range = (u < 1) | (u > n - 2)
    return i0, w, dw, out_of_range


class Toy:
    """The toy map (theta_T, J) -> z for J varying over the angle grid, interpolated in J between stored exact tori."""
    def __init__(self, A, S, Z):
        self.A, self.S = A, S
        self.Zn = np.moveaxis(Z, 2, -1)                    # (nA, nS, N, N, 4)
        self.II, self.JJ = np.meshgrid(np.arange(NG), np.arange(NG), indexing="ij")

    def __call__(self, J1, J2):
        """z and dz/dJ on the angle grid, for actions J1(theta), J2(theta) given on the grid."""
        s = np.sqrt(np.maximum(J1 - J2, 1e-14))
        ia, wa, dwa, oa = lagrange(J1, self.A[0], self.A[1] - self.A[0], len(self.A))
        is_, ws, dws, os_ = lagrange(s, self.S[0], self.S[1] - self.S[0], len(self.S))
        # G: the 4 x 4 block of neighbouring tori for each angle-grid point, all taken at that same theta_T
        G = self.Zn[ia[..., None, None] + np.arange(4)[:, None], is_[..., None, None] + np.arange(4)[None, :],
                    self.II[..., None, None], self.JJ[..., None, None]]          # (N, N, 4, 4, 4)
        Z = np.einsum("ija,ijb,ijabc->cij", wa, ws, G)
        dZa = np.einsum("ija,ijb,ijabc->cij", dwa, ws, G)
        dZs = np.einsum("ija,ijb,ijabc->cij", wa, dws, G)
        dZ1 = dZa + dZs / (2 * s)                          # d/dJ1 at fixed J2 (A = J1, s = sqrt(J1 - J2))
        dZ2 = -dZs / (2 * s)
        return Z, dZ1, dZ2, (oa | os_).sum()


# ------------------------------------------------------------------ torus fit
def mode_set(K, n1max=14, n2max=24):
    """Fourier vectors n of the generating function: the half-plane n1 >= 0 (n and -n are the same real term), the
    symmetry rule n1 + n2 = 0 (mod 3), and no multiple of the resonant vector K. Leaving K out is what makes the fitted
    torus run through the chain: the K term of H cannot be removed by a map that is smooth across the resonance.
    (n1max = 6 is too small: it leaves the (7..9, *) harmonics of H unfitted.)"""
    N = []
    for n1 in range(0, n1max + 1):
        for n2 in range(-n2max, n2max + 1):
            if (n1, n2) == (0, 0) or (n1 == 0 and n2 < 0) or (n1 + n2) % 3:
                continue
            if n1 * K[1] - n2 * K[0] == 0:                 # multiple of K: resonant, left out
                continue
            N.append((n1, n2))
    return np.array(N)


def first_order_guess(Jp, N):
    """s_n, c_n from first-order theory on the toy torus J': solving Omega.dS/dtheta = -(Delta - h_0) harmonic by
    harmonic gives s_n = -2 Re h_n / (n.Omega), c_n = -2 Im h_n / (n.Omega), with h_n the harmonics of H - H_T."""
    T, _ = TOY.torus_EI(*TOY.EI_of_J(Jp))
    Z = T.grid(NG)
    h = np.fft.fft2(H_t(Z) - TOY.H(Jp)) / NG ** 2
    Om = T.Omega
    hn = h[N[:, 0] % NG, N[:, 1] % NG]
    D = N @ Om
    return -2 * hn.real / D, -2 * hn.imag / D


def eval_map(toy, Jp, N, s, c):
    """Image torus of the map with given (s_n, c_n), no fitting: z, rms(H - <H>)."""
    C = np.cos(np.tensordot(N[:, 0], T1, 0) + np.tensordot(N[:, 1], T2, 0))
    Sn = np.sin(np.tensordot(N[:, 0], T1, 0) + np.tensordot(N[:, 1], T2, 0))
    J1 = Jp[0] + np.tensordot(N[:, 0] * s, C, 1) - np.tensordot(N[:, 0] * c, Sn, 1)
    J2 = Jp[1] + np.tensordot(N[:, 1] * s, C, 1) - np.tensordot(N[:, 1] * c, Sn, 1)
    Z, _, _, nout = toy(J1, J2)
    H = H_t(Z)
    return dict(Z=Z, H=H.mean(), rms=H.std(), resid=H - H.mean(), nout=nout)


def fit_torus(toy, Jp, N, p0=None, maxfev=60):
    """Fit the map: choose H' and (s_n, c_n) so that H(z(theta_T)) - H' is as close to 0 as possible on the angle grid.

    The action labels J' are held fixed. Because the image comes from a generating function it is a torus with actions
    exactly J' whatever the s_n, c_n; the fit only decides which such torus is (nearly) invariant under HH.
    Returns dict: p (parameters), H (= H'), rms and resid (of H - H'), Z (image points), J (toy actions on the grid),
    nout (points flagged by lagrange), nfev."""
    phase = np.tensordot(N[:, 0], T1, 0) + np.tensordot(N[:, 1], T2, 0)            # n.theta_T, shape (M, NG, NG)
    C, Sn = np.cos(phase), np.sin(phase)
    M = len(N)

    def actions(p):
        """J_T = J' + dS/dtheta_T on the grid."""
        s, c = p[1:M + 1], p[M + 1:]
        J1 = Jp[0] + np.tensordot(N[:, 0] * s, C, 1) - np.tensordot(N[:, 0] * c, Sn, 1)
        J2 = Jp[1] + np.tensordot(N[:, 1] * s, C, 1) - np.tensordot(N[:, 1] * c, Sn, 1)
        return J1, J2

    def res(p):
        Z, *_ = toy(*actions(p))
        return (H_t(Z) - p[0]).ravel()

    def jac(p):
        Z, dZ1, dZ2, _ = toy(*actions(p))
        g = gradH_t(Z)
        h1, h2 = (g * dZ1).sum(0), (g * dZ2).sum(0)                    # dH/dJ1, dH/dJ2 on the image
        hn = h1[None] * N[:, 0, None, None] + h2[None] * N[:, 1, None, None]   # n.dH/dJ: dH/ds_n = hn cos, dH/dc_n = -hn sin
        Jm = np.concatenate([-np.ones((1, NG, NG)), hn * C, -hn * Sn]).reshape(2 * M + 1, -1)
        return Jm.T

    if p0 is None:
        s0, c0 = first_order_guess(Jp, N)
        p0 = np.concatenate([[E2], s0, c0])
    r = least_squares(res, p0, jac=jac, method="lm", max_nfev=maxfev, xtol=1e-14, ftol=1e-14)
    Z, _, _, nout = toy(*actions(r.x))
    return dict(p=r.x, H=r.x[0], rms=np.sqrt(np.mean(r.fun ** 2)), Z=Z, resid=r.fun.reshape(NG, NG), nout=nout,
                J=actions(r.x), nfev=r.nfev)


# ------------------------------------------------------------------ section curve of an image torus
def section_curve(Z, n2=96):
    """Points (Y, P_Y) where the image torus z(theta_T) (sampled on the grid) crosses x = 0 with p_x > 0:
    trigonometric interpolation in theta1 at each of n2 values of theta2."""
    F = np.fft.fft2(Z, axes=(1, 2)) / NG ** 2
    k = np.fft.fftfreq(NG, 1 / NG)
    pts = []
    for t2 in 2 * np.pi * np.arange(n2) / n2:
        col = (F * np.exp(1j * k[None, None, :] * t2)).sum(2)          # (4, N) Fourier coefficients in theta1
        f = lambda t1: (col * np.exp(1j * k[None, :] * t1)).sum(1).real
        xs = np.array([f(t)[0] for t in TH])
        for i in range(NG):
            j = (i + 1) % NG
            if xs[i] < 0 <= xs[j]:
                a_, b_ = TH[i], TH[i] + 2 * np.pi / NG
                if f(a_)[0] * f(b_)[0] > 0:          # the end value rounds to the wrong side of 0
                    continue
                t = brentq(lambda t1: f(t1)[0], a_, b_, xtol=1e-12)
                z = f(t)
                if z[2] > 0:
                    pts.append(z[[1, 3]])
    return np.array(pts)


def curve_distance(P, Q):
    """Distance from each point of Q to the closed polygon through P (ordered by angle about P's centroid)."""
    c = P.mean(0)
    P = P[np.argsort(np.arctan2(P[:, 1] - c[1], P[:, 0] - c[0]))]
    A, B = P, np.roll(P, -1, axis=0)
    out = []
    for q in Q:
        AB = B - A
        t = np.clip(((q - A) * AB).sum(1) / (AB * AB).sum(1), 0, 1)
        out.append(np.min(np.hypot(*(A + t[:, None] * AB - q).T)))
    return np.array(out)


# ------------------------------------------------------------------ HH periodic orbits of the chains
def hh_orbit_points(name):
    txt = (ROOT / "results" / "chain_barrier.txt").read_text()
    blk = txt.split(f"== E={E_HH} chain {name} side 0")[1].split("==")[0]
    pts = {}
    for kind in ("elliptic", "hyperbolic"):
        y, py = map(float, re.search(kind + r"\s+\(([-\d.]+), ([-\d.]+)\)", blk).groups())
        q = CHAINS[name]["q"]
        def rhs(t, w):
            fx, fy = force_hh(w[0], w[1]); return [w[2], w[3], fx, fy]
        ev = lambda t, w: w[0]; ev.direction = 1
        w0 = [0, y, np.sqrt(2 * (E_HH - phi_hh(0, y)) - py * py), py]
        s = solve_ivp(rhs, (0, 80 * q), w0, method="DOP853", rtol=1e-12, atol=1e-13, events=ev)
        P = s.y_events[0][s.t_events[0] > 1e-6][:q][:, [1, 3]]
        pts[kind] = P * np.array([A_M, 1 / np.sqrt(KAP)])               # HH (y, p_y) -> member (Y, P_Y)
    return pts


# ------------------------------------------------------------------ step 1
def step1():
    out, lines = {}, []
    with Pool(14) as pool:
        for name, c in CHAINS.items():
            K = np.array(c["K"])
            toy = Toy(*toy_grid(name, pool))
            # (a) toy interpolation accuracy: interpolated vs exact tori at off-node actions
            rng = np.random.default_rng(1)
            errs = []
            for _ in range(4):
                Jt = np.array([c["J1"] + rng.uniform(-0.6, 0.6) * c["dA"],
                               0.0]); Jt[1] = Jt[0] - (c["B"] + rng.uniform(-0.5, 0.5) * c["dB"][0])
                Zi, *_ = toy(np.full((NG, NG), Jt[0]), np.full((NG, NG), Jt[1]))
                Ze = TOY.torus_EI(*TOY.EI_of_J(Jt))[0].grid(NG)
                errs.append(np.abs(Zi - Ze).max())
            N = mode_set(K)
            # (b) fits on a 5 x 3 grid of J' around the chain
            Bs = c["B"] + np.linspace(-0.0045, 0.0045, 5)     # +- the chain's half-width in J1 - J2
            As = c["J1"] + np.array([-0.003, 0.0, 0.003])
            fits = {}
            for A in As:
                for B in Bs:
                    Jp = np.array([A, A - B])
                    fits[(A, B)] = f = fit_torus(toy, Jp, N)
                    print(f"{name} J'=({A:.4f}, {A - B:.4f}): H' {f['H']:.8f} rms {f['rms']:.2e} "
                          f"(nfev {f['nfev']}, {f['nout']} grid points outside the toy grid)", flush=True)
            # quadratic H'(J') -> Omega', J'_res
            X = np.array([[A, A - B] for (A, B) in fits]); Hs = np.array([f["H"] for f in fits.values()])
            Xc = X - X.mean(0)
            Vm = np.column_stack([np.ones(len(X)), Xc, Xc[:, 0] ** 2, Xc[:, 0] * Xc[:, 1], Xc[:, 1] ** 2])
            co, *_ = np.linalg.lstsq(Vm, Hs, rcond=None)
            fitq = np.sqrt(np.mean((Vm @ co - Hs) ** 2))
            Hq = lambda J: co @ np.array([1, *(J - X.mean(0)), *(lambda d: (d[0] ** 2, d[0] * d[1], d[1] ** 2))(J - X.mean(0))])
            Om = lambda J: (lambda d: np.array([co[1] + 2 * co[3] * d[0] + co[4] * d[1], co[2] + co[4] * d[0] + 2 * co[5] * d[1]]))(J - X.mean(0))
            # J'_res on the shell: along B at A chosen so that H' = E2
            def J_on_shell(B):
                A = brentq(lambda A: Hq(np.array([A, A - B])) - E2, As[0] - 0.02, As[-1] + 0.02)
                return np.array([A, A - B])
            Bres = brentq(lambda B: K @ Om(J_on_shell(B)), Bs[0], Bs[-1])
            Jres = J_on_shell(Bres)
            fr = fit_torus(toy, Jres, N)
            f0 = eval_map(toy, Jres, N, np.zeros(len(N)), np.zeros(len(N)))        # unmapped toy torus J'_res
            f1 = eval_map(toy, Jres, N, *first_order_guess(Jres, N))              # first-order map
            # residual's dominant harmonic
            R = np.fft.fft2(fr["resid"]) / NG ** 2
            R[0, 0] = 0
            i = np.unravel_index(np.argmax(np.abs(R)), R.shape)
            kdom = tuple(int(v) for v in np.fft.fftfreq(NG, 1 / NG)[list(i)])
            hK = 2 * abs(R[K[0] % NG, K[1] % NG])
            # section curves and the HH periodic orbits
            hh = hh_orbit_points(name)
            curves = {lab: section_curve(f["Z"]) for lab, f in (("mapped", fr), ("unmapped", f0), ("first order", f1))}
            d = {lab: {k: curve_distance(P, Q) for k, Q in hh.items()} for lab, P in curves.items()}
            rad = np.sqrt(np.mean(((curves["mapped"] - curves["mapped"].mean(0)) ** 2).sum(1)))
            out[name] = dict(K=K, Jres=Jres, fits=fits, fr=fr, f0=f0, f1=f1, curves=curves, hh=hh, d=d, Om=Om(Jres),
                             co=co)
            lines += [f"== chain {name}, K = {tuple(K)} (HH energy E = {E_HH}; member units unless stated)",
                      f"  toy interpolation: max |z_interp - z_exact| over 4 off-node tori = {max(errs):.1e}",
                      f"  modes fitted: {len(N)} (n1 <= 14, |n2| <= 24, n1 + n2 = 0 mod 3, multiples of K omitted)",
                      f"  H'(J') quadratic fit residual {fitq:.1e} over {len(Hs)} fitted tori",
                      f"  resonant torus J'_res = ({Jres[0]:.6f}, {Jres[1]:.6f}); Omega' = ({Om(Jres)[0]:.6f}, {Om(Jres)[1]:.6f});"
                      f" K.Omega' = {K @ Om(Jres):+.1e}",
                      f"  enclosed section area of the resonant torus 2 pi (J1' - J2') = {2 * np.pi * (Jres[0] - Jres[1]) * SC:.4f}"
                      f" (HH units)",
                      f"  rms(H - <H>)/E on the torus J'_res: unmapped toy torus {f0['rms'] / E2:.2e}, first-order map "
                      f"{f1['rms'] / E2:.2e}, fitted map {fr['rms'] / E2:.2e}",
                      f"  dominant harmonic of the fitted torus's residual: {kdom} (K = {tuple(K)}); |resid_K| x 2 = {hK:.2e}"
                      f" = rms {fr['rms']:.2e} x {hK / fr['rms']:.2f}",
                      f"  distance of HH's periodic orbits of the chain from the image torus's section curve "
                      f"(curve rms radius {rad:.4f}):"]
            for lab in ("unmapped", "first order", "mapped"):
                lines.append(f"     {lab:12s}: stable orbit {d[lab]['elliptic'].mean():.2e} (max {d[lab]['elliptic'].max():.2e}),"
                             f"  unstable orbit {d[lab]['hyperbolic'].mean():.2e} (max {d[lab]['hyperbolic'].max():.2e})")
            print("\n".join(lines[-12:]), flush=True)
    (ROOT / "results" / "torus_mapping_step1.txt").write_text("\n".join(lines) + "\n")
    for v in out.values():
        for f in [*v["fits"].values(), v["fr"], v["f0"], v["f1"]]:
            f.pop("Z", None); f.pop("J", None)
    (ROOT / "results" / "torus_mapping_step1.pkl").write_bytes(pickle.dumps(out))


# ------------------------------------------------------------------ step 2
def param_derivs(fits, Jres):
    """d(parameter)/dJ' at J'_res for every map parameter (H', s_n, c_n): quadratic fit over the fitted tori."""
    X = np.array([[A, A - B] for (A, B) in fits]); P = np.array([f["p"] for f in fits.values()])
    Xc = X - X.mean(0)
    V = np.column_stack([np.ones(len(X)), Xc, Xc[:, 0] ** 2, Xc[:, 0] * Xc[:, 1], Xc[:, 1] ** 2])
    co, *_ = np.linalg.lstsq(V, P, rcond=None)
    d = Jres - X.mean(0)
    dP1 = co[1] + 2 * co[3] * d[0] + co[4] * d[1]
    dP2 = co[2] + co[4] * d[0] + 2 * co[5] * d[1]
    fitres = np.sqrt(np.mean((V @ co - P) ** 2, 0))
    return dP1, dP2, fitres


def new_angle_coeffs(toy, Jres, N, p, dP1, dP2, step=1):
    """H on the image torus and the Fourier coefficients of H in the new angles theta' = theta_T + dS/dJ'.
    Integral over theta' done on the uniform theta_T grid with the Jacobian det(d theta'/d theta_T)."""
    M = len(N)
    ph = np.tensordot(N[:, 0], T1, 0) + np.tensordot(N[:, 1], T2, 0)
    C, Sn = np.cos(ph), np.sin(ph)
    f = eval_map(toy, Jres, N, p[1:M + 1], p[M + 1:])
    H = f["resid"]        # H - <H>: the integral of exp(-ik.theta') over the torus vanishes for k != 0, but its grid sum
                          # does not at high |k| (aliasing); subtracting <H> removes that error, which is multiplied by <H>
    ds = [dP1[1:M + 1], dP2[1:M + 1]]; dc = [dP1[M + 1:], dP2[M + 1:]]
    th = [T1 + np.tensordot(ds[i], Sn, 1) + np.tensordot(dc[i], C, 1) for i in range(2)]
    Jm = np.empty((2, 2, NG, NG))
    for i in range(2):
        for j in range(2):
            Jm[i, j] = (i == j) + np.tensordot(N[:, j] * ds[i], C, 1) - np.tensordot(N[:, j] * dc[i], Sn, 1)
    th[1] = T2 + np.tensordot(ds[1], Sn, 1) + np.tensordot(dc[1], C, 1)
    det = Jm[0, 0] * Jm[1, 1] - Jm[0, 1] * Jm[1, 0]
    sl = (slice(None, None, step), slice(None, None, step))

    def coeff(k, new=True):
        if new:
            return np.mean((H * np.exp(-1j * (k[0] * th[0] + k[1] * th[1])) * det)[sl])
        return np.mean((H * np.exp(-1j * (k[0] * T1 + k[1] * T2)))[sl])
    return coeff, det, np.abs(th[0] - T1).max() + np.abs(th[1] - T2).max(), f


def perturbative_hK(name):
    """|h_K| from classical PT about the member's Toda tori (first order h_K; second order |h_K + C_K|) at the
    second-order resonance, and from PT about H_ref (V1; V1 + V2), all at E = 0.105, k1 <= 7."""
    if "--k7" not in sys.argv:
        sys.argv.append("--k7")
    from resonances import load_rows_file, U
    from second_order import Grid2
    from second_order_full import C_field
    from scipy.interpolate import RectBivariateSpline as RBS
    K = CHAINS[name]["K"]
    rs = sorted([o for o in load_rows_file("structural_rows.pkl") if abs(o["E"] - E_HH) < 1e-4 and o["rows"]],
                key=lambda r: r["E_T"])
    g = Grid2(rs)
    us = np.linspace(0.35, 0.96, 400)
    ET = np.array([g.ET_on(E2, u, 2) for u in us])
    sK = np.array([np.array(K) @ g.freqs(e, u, 2) for e, u in zip(ET, us)])
    i = np.nonzero(np.sign(sK[:-1]) != np.sign(sK[1:]))[0][-1]
    fr = sK[i] / (sK[i] - sK[i + 1]); u_r = us[i] + fr * (us[i + 1] - us[i]); E_r = ET[i] + fr * (ET[i + 1] - ET[i])
    sel = U >= 0.3 - 1e-9
    from resonances import K1_MAX, K2_MAX
    hc = np.array([[t["h"][K[0] + K1_MAX, K[1] + K2_MAX] for t in r["rows"]] for r in rs])[:, sel]
    h1 = RBS(g.ET, U[sel], hc.real).ev(E_r, u_r) + 1j * RBS(g.ET, U[sel], hc.imag).ev(E_r, u_r)
    Ck = C_field(rs, g, K, [(E_r, u_r)], 0.3)[0]
    L = pickle.loads((ROOT / "results" / f"second_order_layer_k7_E{E_HH:.4f}.pkl").read_bytes())["circ"]["ch"]
    c = [c for c in L if c["mn"] == tuple(K)][0]
    # HH itself: its stable and unstable q-orbits differ in reduced action by Delta S = 4 |h_K| T_q (the pendulum's
    # energy barrier 4|h_K| over one period T_q), so |h_K| = Delta S / (4 T_q), converted to member energy (/ kappa)
    txt = (ROOT / "results" / "chain_barrier.txt").read_text()
    blk = txt.split(f"== E={E_HH} chain {name} side 0")[1].split("==")[0]
    Ts = [float(x) for x in re.findall(r"T ([0-9.]+)", blk)][:2]
    dS = abs(float(re.search(r"DeltaS \(hyp - ell\) = ([-+0-9.e]+)", blk).group(1)))
    return dict(toda1=abs(h1), toda2=abs(h1 + Ck), href1=abs(c["V1"]), href2=abs(c["V1"] + c["V2"]),
                hh=dS / (4 * np.mean(Ts) * KAP))


def step2():
    S1 = pickle.loads((ROOT / "results" / "torus_mapping_step1.pkl").read_bytes())
    lines, out = [], {}
    for name, v in S1.items():
        K = np.array(CHAINS[name]["K"])
        d = np.load(ROOT / "results" / f"torus_mapping_toy_{name.replace('/', '-')}.npz")
        toy = Toy(d["A"], d["S"], d["Z"])
        N = mode_set(K)
        p = v["fr"]["p"]
        dP1, dP2, pres = param_derivs(v["fits"], v["Jres"])
        coeff, det, dth, f = new_angle_coeffs(toy, v["Jres"], N, p, dP1, dP2)
        coeff32, *_ = new_angle_coeffs(toy, v["Jres"], N, p, dP1, dP2, step=2)
        hK = {m: coeff(m * K) for m in (1, 2, 3)}
        hK_toy = coeff(K, new=False)
        # largest coefficients of H in the new angles (excluding k = 0), from a coarse scan of |k| <= 30
        cand = [(k1, k2) for k1 in range(0, 15) for k2 in range(-30, 31) if (k1, k2) != (0, 0) and not (k1 == 0 and k2 < 0)]
        amp = sorted(((abs(coeff(np.array(k))), k) for k in cand), reverse=True)[:5]
        # mode-set dependence: refit at J'_res with n1 <= 10, toy-angle coefficient
        N10 = mode_set(K, 10, 24)
        f10 = fit_torus(toy, v["Jres"], N10)
        hK10 = abs(np.mean(f10["resid"] * np.exp(-1j * (K[0] * T1 + K[1] * T2))))
        pt = perturbative_hK(name)
        out[name] = dict(hK=hK, hK_toy=hK_toy, hK32=coeff32(K), hK10=hK10, top=amp, pt=pt, dth=dth,
                         det=(det.min(), det.max()))
        lines += [f"== chain {name}, K = {tuple(K)}: Fourier coefficients of H on the fitted resonant torus J'_res, "
                  f"HH energy E = {E_HH} (member units)",
                  f"  new angles theta' = theta_T + dS/dJ': max |theta' - theta_T| = {dth:.2e} rad; det(d theta'/d theta_T) "
                  f"in [{det.min():.4f}, {det.max():.4f}]; quadratic fit of the map parameters over the 15 tori: max rms "
                  f"{pres.max():.1e}",
                  f"  |h_K|   new angles {abs(hK[1]):.4e}  (32^2 subgrid {abs(coeff32(K)):.4e});  toy angles {abs(hK_toy):.4e};"
                  f"  toy angles with modes n1 <= 10: {hK10:.4e}",
                  f"  harmonics: |h_2K| {abs(hK[2]):.2e}, |h_3K| {abs(hK[3]):.2e}  (ratios to |h_K|: {abs(hK[2]) / abs(hK[1]):.3f}, "
                  f"{abs(hK[3]) / abs(hK[1]):.3f})",
                  f"  five largest |h_k| of H in the new angles (k != 0): " + ", ".join(f"{k}: {a:.2e}" for a, k in amp),
                  f"  perturbative |h_K|: classical about the member's Toda tori, 1st order {pt['toda1']:.4e}, "
                  f"2nd order {pt['toda2']:.4e};  about H_ref, 1st order {pt['href1']:.4e}, 2nd order {pt['href2']:.4e}",
                  f"  HH's own barrier (stable/unstable q-orbit action difference / 4 T_q): |h_K| = {pt['hh']:.4e};  ratios to "
                  f"it: mapped torus, new angles {abs(hK[1]) / pt['hh']:.4f}; toy angles {abs(hK_toy) / pt['hh']:.4f}; "
                  f"H_ref 2nd order {pt['href2'] / pt['hh']:.4f}; classical 2nd order {pt['toda2'] / pt['hh']:.4f}"]
        print("\n".join(lines[-7:]), flush=True)
    (ROOT / "results" / "torus_mapping_step2.txt").write_text("\n".join(lines) + "\n")
    (ROOT / "results" / "torus_mapping_step2.pkl").write_bytes(pickle.dumps(out))


def plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from todahh import plotstyle as ps
    ps.use()
    D = pickle.loads((ROOT / "results" / "torus_mapping_step1.pkl").read_bytes())
    fig, ax = plt.subplots(1, 2, figsize=(12.5, 5.4), layout="constrained")
    s = np.array([1 / A_M, np.sqrt(KAP)])                                # member -> HH (y, p_y)
    for a_, (name, v) in zip(ax, D.items()):
        for lab, st, col in (("unmapped", ":", "C0"), ("first order", "--", "C1"), ("mapped", "-", "C2")):
            P = v["curves"][lab] * s
            c = P.mean(0); P = P[np.argsort(np.arctan2(P[:, 1] - c[1], P[:, 0] - c[0]))]
            P = np.vstack([P, P[:1]])
            a_.plot(P[:, 0], P[:, 1], st, color=col, lw=1.6,
                    label={"unmapped": "toy torus J′ (no map)", "first order": "1st-order map",
                           "mapped": "fitted torus map"}[lab])
        a_.plot(*(v["hh"]["elliptic"] * s).T, "ko", ms=6, label="HH stable periodic orbit (numerical)")
        a_.plot(*(v["hh"]["hyperbolic"] * s).T, "kx", ms=8, mew=2, label="HH unstable periodic orbit (numerical)")
        a_.set(title=f"{name} chain: resonant torus J′_res, HH energy E = {E_HH}", xlabel=ps.SECTION_Y, ylabel=ps.SECTION_PY)
    ax[0].legend(fontsize=8)
    fig.suptitle("Step 1: does the image of the resonant torus pass through the chain's island centres (●) "
                 "and X points (×)?  section x = 0, p_x > 0", fontsize=10.5)
    fig.savefig(ps.figpath("torus_mapping__step1.png"))


# ------------------------------------------------------------------ step 3
def Hq_model(fits):
    """H'(J') near the chain, the integrable Hamiltonian the mapped tori define. Quadratic H'(J') over the fitted tori: returns (H, gradient, Hessian) functions."""
    X = np.array([[A, A - B] for (A, B) in fits]); Hs = np.array([f["H"] for f in fits.values()])
    m = X.mean(0); Xc = X - m
    V = np.column_stack([np.ones(len(X)), Xc, Xc[:, 0] ** 2, Xc[:, 0] * Xc[:, 1], Xc[:, 1] ** 2])
    co, *_ = np.linalg.lstsq(V, Hs, rcond=None)
    Hf = lambda J: co @ np.array([1, *(J - m), (J - m)[0] ** 2, (J - m)[0] * (J - m)[1], (J - m)[1] ** 2])
    gf = lambda J: np.array([co[1] + 2 * co[3] * (J - m)[0] + co[4] * (J - m)[1],
                             co[2] + co[4] * (J - m)[0] + 2 * co[5] * (J - m)[1]])
    Hess = np.array([[2 * co[3], co[4]], [co[4], 2 * co[5]]])
    return Hf, gf, Hess


def hh_shear(Ac, lo=0.012, hi=0.045):
    """dρ/dA (HH units) of HH's own regular loop-side tori either side of a chain at area Ac (chain-locked orbits
    with near-rational ρ excluded); linear fit."""
    from fractions import Fraction
    H = np.load(ROOT / "results" / f"hh_rho_area_E{E_HH:.4f}.npz")["rows"]
    h = H[H[:, 0] == 0]
    h = h[[abs(Fraction(x).limit_denominator(40) - x) > 1e-4 for x in h[:, 1]]]
    d = np.abs(h[:, 2] - Ac)
    h = h[(d > lo) & (d < hi)]
    c = np.polyfit(h[:, 2] - Ac, h[:, 1], 2)
    return c[1], c[2], len(h)


def step3():
    S1 = pickle.loads((ROOT / "results" / "torus_mapping_step1.pkl").read_bytes())
    S2 = pickle.loads((ROOT / "results" / "torus_mapping_step2.pkl").read_bytes())
    rep = (ROOT / "results" / "second_order_layer_k7.txt").read_text().split("===== E = 0.1050")[1].split("=====")[0]
    lines, out = [], {}
    for name, v in S1.items():
        K = np.array(CHAINS[name]["K"]); q = CHAINS[name]["q"]
        Hf, gf, Hess = Hq_model(v["fits"])
        hK = abs(S2[name]["hK"][1])
        # energy shell, parametrised by B = J1 - J2 (section area A = 2 pi B, member units)
        def J_on_shell(B):
            """The torus on the energy shell H'(J') = E'' with the given J1' - J2' = B."""
            A = brentq(lambda A: Hf(np.array([A, A - B])) - E2, v["Jres"][0] - 0.03, v["Jres"][0] + 0.03)
            return np.array([A, A - B])

        def rho(B):
            """Section rotation number about the loop orbit, Omega2' / (Omega1' + Omega2')."""
            Om = gf(J_on_shell(B))
            return Om[1] / Om.sum()
        Br = v["Jres"][0] - v["Jres"][1]
        h_ = 1e-5
        drho_dA_m = (rho(Br + h_) - rho(Br - h_)) / (2 * h_) / (2 * np.pi)          # per member area
        w_tau = gf(v["Jres"]).sum()                                                    # section crossing frequency
        # pendulum half-width in section area, DERIVATIONS section 8
        dA_m = 4 * np.sqrt(np.pi * hK / (w_tau * abs(drho_dA_m)))                     # half-width, member area
        A_c = 2 * np.pi * Br * SC
        W = 2 * dA_m * SC                                                              # full width, HH area
        # fixed-I pendulum for comparison: G = K.H''.K, half-width in p 2 sqrt(2|h|/|G|), area 2 pi q per unit p
        G = K @ Hess @ K
        W_I = 2 * 2 * np.sqrt(2 * hK / abs(G)) * 2 * np.pi * q * SC
        # HH: shear of its own tori, and measured gap (second_order_layer_k7.txt: crossing gap [plateau gap])
        s1, s2, nh = hh_shear(A_c)
        m = re.search(rf"\s{name}\s+\({K[0]}, {K[1]}\).*\|\s*([\d.]+)\s*\[([\d.]+)\]", rep)
        gap, gap_pl = (float(m.group(1)), float(m.group(2))) if m else (np.nan, np.nan)
        # predicted split of the stable and unstable points from the action dependence of |h_K|
        toy = Toy(*[np.load(ROOT / "results" / f"torus_mapping_toy_{name.replace('/', '-')}.npz")[k] for k in ("A", "S", "Z")])
        N = mode_set(K)
        hs, Xs = [], []
        for (A, B), f in v["fits"].items():
            Jp = np.array([A, A - B])
            d1, d2, _ = param_derivs(v["fits"], Jp)
            co_, *_ = new_angle_coeffs(toy, Jp, N, f["p"], d1, d2)
            hs.append(abs(co_(K))); Xs.append(Jp)
        Xs, hs = np.array(Xs), np.array(hs)
        gh, *_ = np.linalg.lstsq(np.column_stack([np.ones(len(Xs)), Xs - v["Jres"]]), hs, rcond=None)
        dh_dp = K @ gh[1:]                                                             # along J' = J'_res + K p
        p_e = 2 * dh_dp / G if G > 0 else -2 * dh_dp / G        # elliptic point: cos(psi) = -1 if G > 0, +1 if G < 0
        split = 2 * abs(p_e) * 2 * np.pi * q * SC                                      # |A_e - A_h|, HH area
        out[name] = dict(A_c=A_c, W=W, W_I=W_I, dA=dA_m * SC, drho_dA=drho_dA_m / SC, hh_shear=s1, w_tau=w_tau,
                         gap=gap, gap_pl=gap_pl, split=split, stable_outside=(p_e * q > 0), dh_dp=dh_dp, G=G)
        lines += [f"== chain {name}, K = {tuple(K)}, HH energy E = {E_HH}  (areas in HH units)",
                  f"  resonant torus at A = {A_c:.4f};  |h_K| = {hK:.4e} (step 2);  section crossing frequency "
                  f"omega = {w_tau:.5f} (member units)",
                  f"  twist on the energy shell: d rho/dA = {drho_dA_m / SC:+.4f} (mapped tori);  HH's own tori either side: "
                  f"{s1:+.4f} (linear term of a quadratic fit, {nh} tori)",
                  f"  pendulum full width (max) 2 x 4 sqrt(pi |h_K| / (omega |d rho/dA|)) = {W:.4f};  "
                  f"angle-averaged gap (2/pi) x width = {2 / np.pi * W:.4f}",
                  f"     [fixed-I pendulum with G = K.H''.K = {G:+.4f}: full width {W_I:.4f}]",
                  f"  HH measured: gap in unlocked tori at rho = p/q {gap:.4f}  [plateau gap {gap_pl:.4f}];  "
                  f"width implied by HH's barrier and HH's shear 2 sqrt(2|dS|/(q rho')) uses the same pendulum relation",
                  f"  split of island centres and X points from d|h_K|/dp = {dh_dp:+.3e}: |A_stable - A_unstable| = "
                  f"{split:.4f}; island centres {'outside' if p_e * q > 0 else 'inside'} the resonant torus"]
        print("\n".join(lines[-7:]), flush=True)
    a, b = out["1/5"], out["1/8"]
    s = (a["dA"] + b["dA"]) / (b["A_c"] - a["A_c"])
    lines += ["", f"Chirikov parameter for 1/5 and 1/8 at E = {E_HH}: s = (half-width 1/5 + half-width 1/8) / separation = "
              f"({a['dA']:.4f} + {b['dA']:.4f}) / {b['A_c'] - a['A_c']:.4f} = {s:.3f}"]
    print(lines[-1])
    out["s"] = s
    (ROOT / "results" / "torus_mapping_step3.txt").write_text("\n".join(lines) + "\n")
    (ROOT / "results" / "torus_mapping_step3.pkl").write_bytes(pickle.dumps(out))


def plot_step3():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from fractions import Fraction
    from todahh import plotstyle as ps
    ps.use()
    S1 = pickle.loads((ROOT / "results" / "torus_mapping_step1.pkl").read_bytes())
    S3 = pickle.loads((ROOT / "results" / "torus_mapping_step3.pkl").read_bytes())
    H = np.load(ROOT / "results" / f"hh_rho_area_E{E_HH:.4f}.npz")["rows"]
    h = H[H[:, 0] == 0]
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.8), layout="constrained")
    for a_, name in zip(ax, ("1/5", "1/8")):
        v, r = S1[name], S3[name]
        Hf, gf, _ = Hq_model(v["fits"])
        Bs = np.linspace(*[v["Jres"][0] - v["Jres"][1] + d for d in (-0.0045, 0.0045)], 60)
        rho, A = [], []
        for B in Bs:
            J1 = brentq(lambda J: Hf(np.array([J, J - B])) - E2, v["Jres"][0] - 0.03, v["Jres"][0] + 0.03)
            Om = gf(np.array([J1, J1 - B])); rho.append(Om[1] / Om.sum()); A.append(2 * np.pi * B * SC)
        sel = np.abs(h[:, 2] - r["A_c"]) < 0.05
        locked = np.array([abs(Fraction(x).limit_denominator(40) - x) < 1e-4 for x in h[sel, 1]])
        a_.plot(h[sel][~locked, 2], h[sel][~locked, 1], ".", color="0.3", ms=3, label="HH regular tori (numerical)")
        a_.plot(h[sel][locked, 2], h[sel][locked, 1], ".", color="0.7", ms=3, label="HH orbits locked in chains")
        a_.plot(A, rho, "-", color="C2", lw=2, label="mapped tori: ρ(A) from H′(J′)")
        y = CHAINS[name]["K"][0] / CHAINS[name]["q"]
        a_.fill_betweenx([y - 0.004, y + 0.004], r["A_c"] - r["W"] / 2, r["A_c"] + r["W"] / 2, color="C2", alpha=0.3,
                         label=f"predicted island full width {r['W']:.4f}")
        a_.axhline(y, color="0.6", lw=0.6)
        a_.set(title=f"{name} chain, HH energy E = {E_HH}", xlabel="enclosed section area (HH units)",
               ylabel="rotation number ρ about the loop orbit")
        a_.legend(fontsize=8)
    fig.suptitle(f"Step 3: twist and island width from the mapped tori against HH tori (section x = 0, p_x > 0); "
                 f"Chirikov s(1/5, 1/8) = {S3['s']:.3f}", fontsize=10.5)
    fig.savefig(ps.figpath("torus_mapping__step3.png"))


def plot_step2():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from todahh import plotstyle as ps
    ps.use()
    D = pickle.loads((ROOT / "results" / "torus_mapping_step2.pkl").read_bytes())
    labs = ["classical PT about\nToda tori, 1st order", "classical PT,\n2nd order", "PT about H_ref,\n1st order",
            "PT about H_ref,\n2nd order", "mapped torus,\ntoy angles", "mapped torus,\nnew angles θ′"]
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6), layout="constrained", sharey=True)
    for a_, (name, v) in zip(ax, D.items()):
        pt = v["pt"]
        vals = np.array([pt["toda1"], pt["toda2"], pt["href1"], pt["href2"], abs(v["hK_toy"]), abs(v["hK"][1])]) / pt["hh"]
        cols = ["C0", "C0", "C1", "C1", "0.6", "C2"]
        a_.bar(range(len(vals)), vals, color=cols, alpha=0.85)
        a_.axhline(1.0, color="k", lw=1.2, label="HH's own barrier (numerical periodic orbits)")
        for i, val in enumerate(vals):
            a_.text(i, min(val, 1.25) + 0.02, f"{val:.3f}", ha="center", fontsize=8)
        a_.set(xticks=range(len(vals)), title=f"{name} chain, HH energy E = {E_HH}", ylim=(0, 1.35))
        a_.set_xticklabels(labs, fontsize=7.5)
    ax[0].set_ylabel("|h_K| / |h_K| implied by HH's barrier  ΔS = 4|h_K| T_q")
    ax[0].legend(fontsize=8, loc="upper left")
    fig.suptitle("Step 2: amplitude of the resonant term K on the torus through the island centres, "
                 "perturbation theory vs torus mapping, against HH", fontsize=10.5)
    fig.savefig(ps.figpath("torus_mapping__step2.png"))


if __name__ == "__main__":
    if "step3" in sys.argv:
        if "--plot" not in sys.argv:
            step3()
        plot_step3()
    elif "step2" in sys.argv:
        if "--plot" not in sys.argv:
            step2()
        plot_step2()
    else:
        if "--plot" not in sys.argv:
            step1()
        plot()

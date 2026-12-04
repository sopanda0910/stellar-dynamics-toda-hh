"""Checks suggested by the collaborator's notebooks (docs/sections/collaborator_comparison.md, section 4).

Parts (python scripts/collab_checks.py <part> ...; each writes results/collab_checks_<part>.txt):
  endpoints  exact results at the ends u = +-1 of the Toda torus family, against our numerics:
             * I_max(E) = (1 + 8E)^{3/2} - 1 (Lax-matrix discriminant bound) vs resonances.loop_centres;
             * the loop periodic orbit lies on S(q) = e^{-z1} + e^{-z2} + e^{-z3} = 3 sqrt(1 + 8E)
               (z1,2 = 2y +- 2 sqrt3 x, z3 = -4y): its section points vs our loop centres, and S conserved
               along it;
             * the stored tori extrapolated to u -> 1 (grid stops at 0.97) vs the loop orbit:
               J1 - J2 -> 0, Omega1 + Omega2 -> 2 pi / T_loop, rho = Omega2/(Omega1 + Omega2) -> rotation number
               of the loop orbit's monodromy (Toda, so the orbit is parabolic-free elliptic and rho is exact).
  fftres     are the stored Fourier coefficients resolved? h_k of Delta'' on 32^2, 64^2 (production) and
             128^2 angle grids for member tori at E = 0.105; a mode counts as resolved at 64 if
             |h_64| > 10 |h_64 - h_128|. Reported: unresolved modes, the largest |h_64 - h_128|, and the share of
             the second-order weight sum |h_k|^2 / |k.Omega| carried by unresolved modes.
  integrator DOP853 (rtol 1e-12, used throughout) vs an independent 6th-order symplectic integrator
             (Yoshida 1990, solution A) on a regular HH orbit: section crossings and rotation number.
"""
import pickle
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from resonances import U, K2_MAX, line_I, loop_centres  # noqa: E402
from todahh.potentials import phi_toda, force_toda, phi_hh, force_hh, henon_integral, SQ3  # noqa: E402
from todahh.toda_torus import TodaTorus, section_point  # noqa: E402

OUT = []


def say(s=""):
    print(s, flush=True)
    OUT.append(s)


def _ev(t, w):
    return w[0]
_ev.direction = 1


def rhs_of(force):
    def rhs(t, w):
        fx, fy = force(w[0], w[1])
        return [w[2], w[3], fx, fy]
    return rhs


# ===================================================================== endpoints
def S_tilde(x, y):
    return np.exp(-(2 * y + 2 * SQ3 * x)) + np.exp(-(2 * y - 2 * SQ3 * x)) + np.exp(4 * y)


def loop_orbit(E):
    """Section points of the two loop orbits from the closed form: roots on x = 0 of 2 e^{-2y} + e^{4y} = 3 lam."""
    lam = np.sqrt(1 + 8 * E)
    f = lambda y: 2 * np.exp(-2 * y) + np.exp(4 * y) - 3 * lam
    ymin = -np.log(1.0) / 6          # minimum of 2e^{-2y} + e^{4y} is at y = 0 (value 3)
    return brentq(f, -3, ymin), brentq(f, ymin, 3)


def monodromy_rho(E, y):
    """Period T of the orbit through (x=0, y, p_y=0) and the rotation number of its section map (from the trace)."""
    rhs = rhs_of(force_toda)

    def mp(z):
        w0 = [0, z[0], np.sqrt(2 * (E - phi_toda(0, z[0])) - z[1] ** 2), z[1]]
        s = solve_ivp(rhs, (0, 30), w0, method="DOP853", rtol=1e-12, atol=1e-13, events=_ev)
        i = np.where(s.t_events[0] > 1e-3)[0][0]
        return s.y_events[0][i][[1, 3]], s.t_events[0][i]
    z = np.array([y, 0.0])
    F, T = mp(z)
    J = np.empty((2, 2))
    for j in range(2):
        d = np.zeros(2); d[j] = 1e-7
        J[:, j] = (mp(z + d)[0] - mp(z - d)[0]) / 2e-7
    return T, np.arccos(np.clip(np.trace(J) / 2, -1, 1)) / (2 * np.pi), np.abs(F - z).max()


def part_endpoints():
    say("I_max(E): closed form (1 + 8E)^{3/2} - 1 vs numerical maximum of I on the line p_y = 0 (loop_centres)")
    for E in (0.01, 0.05, 1 / 12, 0.105, 0.125, 0.145, 0.163, 0.2):
        ya, yb, Imax = loop_centres(E)
        exact = (1 + 8 * E) ** 1.5 - 1
        y1, y2 = loop_orbit(E)
        say(f"  E_T={E:.4f}: I_max numerical {Imax:.12f}  exact {exact:.12f}  rel.diff {abs(Imax / exact - 1):.1e};"
            f"  loop centres y numerical ({ya:+.10f}, {yb:+.10f})  closed form ({y1:+.10f}, {y2:+.10f})")
    # S conserved along the loop orbit
    E = 0.105
    y1, y2 = loop_orbit(E)
    w0 = section_point(E, y2, 0.0)
    s = solve_ivp(rhs_of(force_toda), (0, 60), w0, method="DOP853", rtol=1e-12, atol=1e-13, dense_output=True)
    tt = np.linspace(0, 60, 4001); Z = s.sol(tt)
    lam = np.sqrt(1 + 8 * E)
    say(f"loop orbit from the closed-form point, E_T = {E}: max |S/(3 sqrt(1+8E)) - 1| over t <= 60: "
        f"{np.abs(S_tilde(Z[0], Z[1]) / (3 * lam) - 1).max():.1e};  I/I_max at start {henon_integral(w0) / ((1 + 8 * E) ** 1.5 - 1):+.12f}")

    # stored tori extrapolated to u -> +1 vs the loop orbit
    say("")
    say("stored Toda tori (results/resonance_rows.pkl, plain Toda) extrapolated to u -> 1 (quadratic in u on the last 6 nodes)")
    R = pickle.loads((ROOT / "results" / "resonance_rows.pkl").read_bytes())
    for r in sorted(R, key=lambda r: r["E_T"])[::7]:
        E_T = r["E_T"]
        T_ = r["rows"]
        us = np.array([t["u"] for t in T_])[-6:]
        J = np.array([t["J"] for t in T_])[-6:]; Om = np.array([t["Om"] for t in T_])[-6:]
        ext = lambda v: np.polyval(np.polyfit(us, v, 2), 1.0)
        dJ = ext(J[:, 0] - J[:, 1]) / ext(J[:, 0])
        wc = ext(Om.sum(1)); rho = ext(Om[:, 1] / Om.sum(1))
        y1, y2 = loop_orbit(E_T)
        Tl, rho_l, res = monodromy_rho(E_T, y2)
        say(f"  E_T={E_T:.5f}: (J1-J2)/J1 -> {dJ:+.1e};  Omega1+Omega2 -> {wc:.7f} vs 2pi/T_loop {2 * np.pi / Tl:.7f} "
            f"({wc * Tl / (2 * np.pi) - 1:+.1e});  rho -> {rho:.6f} vs loop monodromy {rho_l:.6f} ({rho - rho_l:+.1e});"
            f"  closure {res:.0e}")


# ======================================================================= fftres
def part_fftres(E=0.105):
    from rows_k7 import member, rebuild
    a, kap = member(E)
    fn = lambda X, Y: phi_hh(X / a, Y / a) / kap - phi_toda(X, Y)
    R = pickle.loads((ROOT / "results" / "structural_rows_k7.pkl").read_bytes())
    rs = sorted([o for o in R if abs(o["E"] - E) < 1e-4], key=lambda r: r["E_T"])
    r = rs[len(rs) // 2]
    k1s, k2s = np.arange(-7, 8), np.arange(-K2_MAX, K2_MAX + 1)
    say(f"member tori at E = {E} (E_T = {r['E_T']:.5f}); production grid 64^2, compared with 32^2 and 128^2")
    for u0 in (0.9, 0.5, 0.05, -0.5):
        j = int(np.argmin(np.abs(U - u0)))
        t = r["rows"][j]
        T = rebuild(r["E_T"], t)
        H = {}
        for n in (32, 64, 128):
            c, _, _ = T.fourier(fn=fn, n=n)
            H[n] = c[np.ix_(k1s % n, k2s % n)] if n > 32 else None
            if n == 32:   # 32^2 can only hold |k| < 16: compare on that sub-block
                H32 = {(k1, k2): c[k1 % n, k2 % n] for k1 in k1s for k2 in range(-15, 16)}
        h64, h128 = H[64], H[128]
        err = np.abs(h64 - h128)
        hmax = np.abs(h128).max()
        big = np.abs(h128) > 1e-9 * hmax
        unres = big & (np.abs(h64) <= 10 * err)
        Om = np.asarray(t["Om"])
        K1, K2 = np.meshgrid(k1s, k2s, indexing="ij")
        div = np.abs(K1 * Om[0] + K2 * Om[1])
        wgt = np.where((K1 != 0) & (div > 0.02 * Om[0]), np.abs(h128) ** 2 / np.where(div > 0, div, 1), 0.0)
        e32 = max(abs(H32[(k1, k2)] - h128[k1 + 7, k2 + K2_MAX]) for k1 in k1s for k2 in range(-15, 16)) / hmax
        say(f"  u={U[j]:+.3f}: max|h64-h128|/max|h| = {err.max() / hmax:.1e}  (32^2 vs 128^2 on |k2|<16: {e32:.1e});"
            f"  modes above 1e-9 max|h|: {big.sum()}, unresolved at 64: {unres.sum()}"
            f" (largest |h| among them {np.abs(h128[unres]).max() / hmax if unres.any() else 0:.1e} of max);"
            f"  share of sum |h|^2/|k.Omega| in unresolved modes {wgt[unres].sum() / wgt.sum():.1e}")


# =================================================================== integrator
_Y6 = np.array([0.784513610477560, 0.235573213359357, -1.17767998417887])
_Y6 = np.concatenate([_Y6, [1 - 2 * _Y6.sum()], _Y6[::-1]])     # w3 w2 w1 w0 w1 w2 w3 (Yoshida 1990, solution A)


def yoshida6(w, dt, n, force):
    q, p = np.array(w[:2], float), np.array(w[2:], float)
    out = [np.concatenate([q, p])]
    for _ in range(n):
        for c in _Y6:                       # each stage: leapfrog (drift-kick-drift) of length c dt
            h = c * dt
            q = q + 0.5 * h * p
            p = p + h * np.array(force(q[0], q[1]))
            q = q + 0.5 * h * p
        out.append(np.concatenate([q, p]))
    return np.array(out)


def crossings(t, Z, force):
    i = np.where((Z[:-1, 0] < 0) & (Z[1:, 0] >= 0))[0]
    out = []
    herm = lambda s, f0, f1, d0, d1, dt: ((2 * s**3 - 3 * s**2 + 1) * f0 + (s**3 - 2 * s**2 + s) * dt * d0
                                          + (-2 * s**3 + 3 * s**2) * f1 + (s**3 - s**2) * dt * d1)
    for k in i:                              # cubic Hermite on the step for x (root), y and p_y (values)
        dt = t[k + 1] - t[k]
        s = brentq(lambda s: herm(s, Z[k, 0], Z[k + 1, 0], Z[k, 2], Z[k + 1, 2], dt), 0, 1)
        fy0, fy1 = force(Z[k, 0], Z[k, 1])[1], force(Z[k + 1, 0], Z[k + 1, 1])[1]
        out.append((t[k] + s * dt, herm(s, Z[k, 1], Z[k + 1, 1], Z[k, 3], Z[k + 1, 3], dt),
                    herm(s, Z[k, 3], Z[k + 1, 3], fy0, fy1, dt)))
    return np.array(out)


def part_integrator(E=0.105, t_end=1000.0):
    from resonant_reference import birkhoff_rho
    fam = np.loadtxt(ROOT / "results" / "periodic_families_hh.txt")
    yc = float(np.interp(E, fam[fam[:, 0] == 0][:, 1], fam[fam[:, 0] == 0][:, 2]))   # loop orbit (on p_y = 0)
    y0 = yc - 0.08                                                                      # a regular loop-side torus
    w0 = [0.0, y0, np.sqrt(2 * (E - phi_hh(0, y0))), 0.0]
    s = solve_ivp(rhs_of(force_hh), (0, t_end), w0, method="DOP853", rtol=1e-12, atol=1e-13, events=_ev)
    keep = s.t_events[0] > 1e-6                     # the launch point itself is reported as an event at t = 0
    cd = np.column_stack([s.t_events[0][keep], s.y_events[0][keep, 1], s.y_events[0][keep, 3]])
    say(f"regular HH loop-side orbit, E = {E}, launched at y = {y0:.4f}, p_y = 0, t <= {t_end:.0f}")
    rho_d = abs(birkhoff_rho(np.arctan2(cd[:, 2], cd[:, 1] - yc)))
    for dt in (0.02, 0.01, 0.005):
        n = int(round(t_end / dt))
        Z = yoshida6(w0, dt, n, force_hh)
        t = dt * np.arange(n + 1)
        cy = crossings(t, Z, force_hh)
        m = min(len(cy), len(cd))
        dE = np.abs(0.5 * (Z[:, 2] ** 2 + Z[:, 3] ** 2) + phi_hh(Z[:, 0], Z[:, 1]) - E).max()
        rho_y = abs(birkhoff_rho(np.arctan2(cy[:, 2], cy[:, 1] - yc)))
        say(f"  Yoshida-6 dt={dt}: max |dE| {dE:.1e}; {len(cy)} crossings (DOP853 {len(cd)}); "
            f"max |section point difference| {np.abs(cy[:m, 1:] - cd[:m, 1:]).max():.1e} ; rotation number {rho_y:.10f} vs DOP853 {rho_d:.10f} ({rho_y - rho_d:+.1e})")


if __name__ == "__main__":
    parts = [a for a in sys.argv[1:] if not a.startswith("-")] or ["endpoints", "fftres", "integrator"]
    for p in parts:
        OUT.clear()
        say(f"== {p}")
        globals()[f"part_{p}"]()
        (ROOT / "results" / f"collab_checks_{p}.txt").write_text("\n".join(OUT) + "\n")

"""Vectorised symplectic integration of many orbits at once, with tangent
(variational) vectors for chaos indicators and Hermite-interpolated section
crossings.

All orbits advance in lock-step as numpy arrays, so a 100x100 grid costs about
the same Python overhead as one orbit. The scheme is Yoshida's 4th-order
composition of leapfrog; the tangent vectors are pushed through the
linearisation of the *same* discrete map, so they are the exact tangent map of
the integrator (standard practice for SALI/Lyapunov with symplectic schemes).

Chaos indicators (Skokos 2001; Skokos et al. 2004):
  SALI = min(|u1 + u2|, |u1 - u2|), u_i unit deviation vectors.
  2-dof: regular -> fluctuates about a positive value; chaotic -> 0 exponentially.
  mLCE = finite-time maximal Lyapunov exponent from u1's growth.
"""
import numpy as np

from .potentials import POTENTIALS, SQ3, _toda_exps

# Yoshida (1990) 4th-order coefficients
_CBRT2 = 2.0 ** (1.0 / 3.0)
_W1 = 1.0 / (2.0 - _CBRT2)
_W0 = -_CBRT2 / (2.0 - _CBRT2)
_C = np.array([_W1 / 2, (_W0 + _W1) / 2, (_W0 + _W1) / 2, _W1 / 2])  # drifts
_D = np.array([_W1, _W0, _W1])                                         # kicks


# ------------------------------------------------------------------ Hessians
def hessian_hh(x, y):
    return 1.0 + 2.0 * y, 2.0 * x, 1.0 - 2.0 * y


def hessian_toda(x, y):
    a, b, c = _toda_exps(x, y)
    return (a + b) / 2.0, SQ3 * (a - b) / 6.0, (a + b + 4.0 * c) / 6.0


HESSIANS = {"toda": hessian_toda, "hh": hessian_hh}
R_ESCAPE = 2.0  # orbits with r > R_ESCAPE are flagged as escaped
SALI_CHAOS = 1e-8  # SALI below this => chaotic (also used by grid.py)


# ------------------------------------------------------------------ stepping
def _step(q, p, dq, dp, dt, force, hess):
    """One Yoshida-4 step. q, p: (2, N). dq, dp: (k, 2, N) deviation vectors or None."""
    for i in range(4):
        q = q + _C[i] * dt * p
        if dq is not None:
            dq = dq + _C[i] * dt * dp
        if i < 3:
            fx, fy = force(q[0], q[1])
            p = p + _D[i] * dt * np.array([fx, fy])
            if dq is not None:
                hxx, hxy, hyy = hess(q[0], q[1])
                ddx = -(hxx * dq[:, 0] + hxy * dq[:, 1])
                ddy = -(hxy * dq[:, 0] + hyy * dq[:, 1])
                dp = dp + _D[i] * dt * np.stack([ddx, ddy], axis=1)
    return q, p, dq, dp


def _hermite_crossing(q0, p0, f0, q1, p1, f1, dt):
    """Locate x=0 between two steps with cubic Hermite in s in [0,1] and return
    (s, y, py) at the crossing. Arrays are (2, M)."""
    # x(s) Hermite with derivatives dt*px
    x0, x1 = q0[0], q1[0]
    m0, m1 = dt * p0[0], dt * p1[0]
    s = x0 / (x0 - x1)  # linear first guess
    for _ in range(4):
        h00 = 2 * s**3 - 3 * s**2 + 1; h10 = s**3 - 2 * s**2 + s
        h01 = -2 * s**3 + 3 * s**2;    h11 = s**3 - s**2
        xs = h00 * x0 + h10 * m0 + h01 * x1 + h11 * m1
        dh00 = 6 * s**2 - 6 * s; dh10 = 3 * s**2 - 4 * s + 1
        dh01 = -6 * s**2 + 6 * s; dh11 = 3 * s**2 - 2 * s
        dxs = dh00 * x0 + dh10 * m0 + dh01 * x1 + dh11 * m1
        s = np.clip(s - xs / dxs, 0.0, 1.0)
    h00 = 2 * s**3 - 3 * s**2 + 1; h10 = s**3 - 2 * s**2 + s
    h01 = -2 * s**3 + 3 * s**2;    h11 = s**3 - s**2
    y = h00 * q0[1] + h10 * dt * p0[1] + h01 * q1[1] + h11 * dt * p1[1]
    py = h00 * p0[1] + h10 * dt * f0[1] + h01 * p1[1] + h11 * dt * f1[1]
    return s, y, py


def run(w0, t_end, pot="toda", dt=0.02, tangent=True, record_sos=False,
        renorm_every=10, seed=0):
    """Integrate N orbits w0 (N, 4) to t_end.

    Returns dict with
      w      final states (N, 4)
      sali   (N,) final SALI (if tangent)
      sali_min (N,) running minimum of SALI
      mlce   (N,) finite-time maximal Lyapunov exponent
      sos    list of (orbit_index, t, y, py) arrays, crossings x=0 with px>0
      dE     (N,) max |E - E0| over the run (sampled at renorm steps)
    """
    phi, force = POTENTIALS[pot]
    hess = HESSIANS[pot]
    w0 = np.atleast_2d(np.asarray(w0, dtype=float))
    N = w0.shape[0]
    q = w0[:, :2].T.copy()
    p = w0[:, 2:].T.copy()
    E0 = 0.5 * (p**2).sum(0) + phi(q[0], q[1])

    dq = dp = None
    if tangent:
        rng = np.random.default_rng(seed)
        v = rng.normal(size=(2, 4, N))
        # Gram-Schmidt so the two start orthonormal
        v[0] /= np.linalg.norm(v[0], axis=0)
        v[1] -= (v[1] * v[0]).sum(0) * v[0]
        v[1] /= np.linalg.norm(v[1], axis=0)
        dq, dp = v[:, :2].copy(), v[:, 2:].copy()
        log_growth = np.zeros(N)
        sali_min = np.full(N, np.sqrt(2.0))
        sali = sali_min.copy()
        t_chaos = np.full(N, np.inf)  # first time SALI < SALI_CHAOS

    nsteps = int(np.ceil(t_end / dt))
    dE = np.zeros(N)
    escaped = np.zeros(N, dtype=bool)
    sos_i, sos_t, sos_y, sos_py = [], [], [], []
    if record_sos:
        f_old = np.array(force(q[0], q[1]))

    for n in range(1, nsteps + 1):
        q_old, p_old = q, p
        q, p, dq, dp = _step(q, p, dq, dp, dt, force, hess)

        if record_sos:
            f_new = np.array(force(q[0], q[1]))
            hit = np.nonzero((q_old[0] < 0.0) & (q[0] >= 0.0))[0]
            if hit.size:
                s, y, py = _hermite_crossing(q_old[:, hit], p_old[:, hit], f_old[:, hit],
                                             q[:, hit], p[:, hit], f_new[:, hit], dt)
                sos_i.append(hit); sos_t.append((n - 1 + s) * dt)
                sos_y.append(y); sos_py.append(py)
            f_old = f_new

        if tangent and n % renorm_every == 0:
            nrm = np.sqrt((dq**2).sum(1) + (dp**2).sum(1))  # (2, N)
            log_growth += np.log(nrm[0])
            dq = dq / nrm[:, None, :]
            dp = dp / nrm[:, None, :]
            u1 = np.concatenate([dq[0], dp[0]])
            u2 = np.concatenate([dq[1], dp[1]])
            sali = np.minimum(np.linalg.norm(u1 + u2, axis=0),
                              np.linalg.norm(u1 - u2, axis=0))
            sali_min = np.minimum(sali_min, sali)
            t_chaos[(sali < SALI_CHAOS) & np.isinf(t_chaos)] = n * dt
            # once a pair has collapsed, re-orthogonalise u2 so SALI keeps
            # measuring (it would otherwise underflow); record the minimum
            collapsed = sali < 1e-12
            if collapsed.any():
                v2 = np.concatenate([dq[1], dp[1]])
                v2[:, collapsed] -= (v2[:, collapsed] * u1[:, collapsed]).sum(0) * u1[:, collapsed]
                v2[:, collapsed] /= np.linalg.norm(v2[:, collapsed], axis=0)
                dq[1], dp[1] = v2[:2], v2[2:]
        if n % renorm_every == 0:
            # escape guard (HH above E = 1/6): freeze escapers at a harmless
            # point so they cannot overflow, and flag them
            esc = ((q**2).sum(0) > R_ESCAPE**2) | ~np.isfinite(q).all(0)
            if esc.any():
                escaped |= esc
                q[:, esc] = 0.0; p[:, esc] = 0.0
                if tangent:
                    dq[:, :, esc] = 0.0; dp[:, :, esc] = 0.0
                    dq[0, 0, esc] = 1.0; dq[1, 1, esc] = 1.0
            E = 0.5 * (p**2).sum(0) + phi(q[0], q[1])
            dE = np.maximum(dE, np.where(escaped, 0.0, np.abs(E - E0)))

    out = {"w": np.concatenate([q, p]).T, "dE": dE, "E0": E0, "escaped": escaped}
    if tangent:
        mlce = log_growth / (nsteps // renorm_every * renorm_every * dt)
        out.update(sali=np.where(escaped, np.nan, sali),
                   sali_min=np.where(escaped, np.nan, sali_min),
                   mlce=np.where(escaped, np.nan, mlce),
                   t_chaos=np.where(escaped, np.nan, t_chaos))
    if record_sos:
        if sos_i:
            out["sos"] = (np.concatenate(sos_i), np.concatenate(sos_t),
                          np.concatenate(sos_y), np.concatenate(sos_py))
        else:
            out["sos"] = tuple(np.empty(0) for _ in range(4))
    return out

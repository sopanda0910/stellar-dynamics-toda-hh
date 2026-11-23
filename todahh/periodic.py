"""Periodic orbits as fixed points of the n-th return map of the section
x = 0, p_x > 0 at fixed energy.

The section map P: (y, p_y) -> (y', p_y') is area-preserving. A period-n orbit
satisfies P^n(z) = z; we solve with Newton, using a central-difference Jacobian
of P^n (the integrator is accurate to ~1e-11, so h ~ 1e-6 gives a Jacobian good
to ~1e-5, plenty for Newton).

Stability: for the 2x2 monodromy M = DP^n, det M = 1 and Greene's residue
R = (2 - tr M)/4 classifies the orbit:  0 < R < 1 stable (elliptic, island centre),
R < 0 or R > 1 unstable (hyperbolic / reflection-hyperbolic, X-point).
"""
from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp

from .potentials import POTENTIALS, make_rhs


PARABOLIC_TOL = 1e-4  # |R| below this: degenerate (resonant torus)


def _event_x0(t, w):
    return w[0]
_event_x0.direction = 1


def return_map(z, E, pot="hh", n=1, rtol=1e-12, atol=1e-13, t_max=None):
    """Apply the section map n times to z = (y, p_y). Returns (z_n, period T).
    Raises ValueError if z is not allowed at energy E."""
    phi, force = POTENTIALS[pot]
    rhs = make_rhs(force)
    y, py = z
    ke = 2.0 * (E - phi(0.0, y)) - py * py
    if ke <= 0:
        raise ValueError("point outside allowed region")
    w = np.array([0.0, y, np.sqrt(ke), py])
    T = 0.0
    if t_max is None:
        t_max = 50.0  # one return takes ~2pi; generous cap
    for _ in range(n):
        # step off the section slightly so the event at t=0 is not re-detected
        sol = solve_ivp(rhs, (0.0, t_max), w, method="DOP853", rtol=rtol,
                        atol=atol, events=_event_x0, dense_output=False)
        tev = [t for t in sol.t_events[0] if t > 1e-6]
        if not tev:
            raise RuntimeError("no return to section within t_max")
        idx = np.nonzero(sol.t_events[0] > 1e-6)[0][0]
        w = sol.y_events[0][idx].copy()
        w[0] = 0.0
        T += sol.t_events[0][idx]
    return np.array([w[1], w[3]]), T


def jacobian(z, E, pot="hh", n=1, h=1e-6):
    J = np.empty((2, 2))
    for j in range(2):
        dz = np.zeros(2); dz[j] = h
        zp, _ = return_map(z + dz, E, pot, n)
        zm, _ = return_map(z - dz, E, pot, n)
        J[:, j] = (zp - zm) / (2 * h)
    return J


@dataclass
class PeriodicOrbit:
    z: np.ndarray        # (y, p_y) on the section
    E: float
    n: int               # number of section crossings per period
    T: float             # period in time
    residue: float       # Greene residue (2 - tr M)/4
    M: np.ndarray        # monodromy of P^n
    pot: str

    @property
    def kind(self):
        """'parabolic' (|R| ~ 0: a point on a resonant torus of an integrable
        system, e.g. Toda), 'stable' (0 < R < 1) or 'unstable'."""
        if abs(self.residue) < PARABOLIC_TOL:
            return "parabolic"
        return "stable" if 0.0 < self.residue < 1.0 else "unstable"

    @property
    def stable(self):
        return self.kind == "stable"

    def __repr__(self):
        kind = self.kind
        return (f"PeriodicOrbit({self.pot}, E={self.E:.5g}, n={self.n}, "
                f"y={self.z[0]:.6f}, py={self.z[1]:.6f}, T={self.T:.5f}, "
                f"R={self.residue:.4f}, {kind})")


def find_periodic(z0, E, pot="hh", n=1, tol=1e-10, maxit=30, verbose=False):
    """Newton search for a period-n fixed point starting from z0.
    Returns PeriodicOrbit or None if Newton fails."""
    z = np.asarray(z0, dtype=float).copy()
    try:
        for it in range(maxit):
            zn, T = return_map(z, E, pot, n)
            F = zn - z
            if verbose:
                print(it, z, np.linalg.norm(F))
            if np.linalg.norm(F) < tol:
                M = jacobian(z, E, pot, n)
                return PeriodicOrbit(z, E, n, T, (2.0 - np.trace(M)) / 4.0, M, pot)
            M = jacobian(z, E, pot, n)
            dz = np.linalg.solve(M - np.eye(2), -F)
            # damp large steps
            step = np.linalg.norm(dz)
            if step > 0.05:
                dz *= 0.05 / step
            z = z + dz
    except (ValueError, RuntimeError, np.linalg.LinAlgError):
        return None
    return None


def orbit_points(po, n_out=2000):
    """Sample one full period of a periodic orbit in (x, y)."""
    phi, force = POTENTIALS[po.pot]
    y, py = po.z
    w0 = np.array([0.0, y, np.sqrt(2 * (po.E - phi(0.0, y)) - py * py), py])
    sol = solve_ivp(make_rhs(force), (0.0, po.T), w0, method="DOP853",
                    rtol=1e-12, atol=1e-13, t_eval=np.linspace(0, po.T, n_out))
    return sol.y


def dedupe(orbits, tol=1e-6):
    """Remove duplicates. A period-n orbit has n points on the section, so two
    orbits match if one's z equals any of the other's n section points."""
    out = []
    for po in orbits:
        if po is None:
            continue
        dup = False
        for q in out:
            if q.n != po.n or abs(q.E - po.E) > 1e-12:
                continue
            z = q.z.copy()
            for _ in range(q.n):
                if np.linalg.norm(z - po.z) < tol:
                    dup = True
                    break
                z, _ = return_map(z, q.E, q.pot, 1)
            if dup:
                break
        if not dup:
            out.append(po)
    return out


def continue_family(po, energies, verbose=False):
    """Follow a periodic orbit through a sequence of energies (natural-parameter
    continuation): each Newton solve starts from the previous solution, with a
    linear extrapolation once two points exist. Stops at the first failure
    (fold, bifurcation or the orbit leaving the section) and returns the list
    of PeriodicOrbits found, starting with po."""
    fam = [po]
    for E in energies:
        if len(fam) >= 2 and fam[-1].E != fam[-2].E:
            a, b = fam[-2], fam[-1]
            z0 = b.z + (b.z - a.z) * (E - b.E) / (b.E - a.E)
        else:
            z0 = fam[-1].z
        nxt = find_periodic(z0, E, po.pot, po.n)
        if nxt is None or np.linalg.norm(nxt.z - fam[-1].z) > 0.1:
            if verbose:
                print(f"family lost at E={E:.5f}")
            break
        fam.append(nxt)
    return fam


def scan_periodic(E, pot="hh", n=1, grid=25, threshold=0.05, max_seeds=60):
    """Find period-n orbits from a coarse grid of seeds: keep grid points where
    |P^n(z) - z| is small, Newton-refine them, de-duplicate."""
    from .grid import section_bounds
    y0, y1, pym = section_bounds(E, pot)
    phi, _ = POTENTIALS[pot]
    seeds = []
    for y in np.linspace(y0, y1, grid)[1:-1]:
        for py in np.linspace(-pym, pym, grid)[1:-1]:
            if 2 * (E - phi(0.0, y)) - py * py <= 1e-8:
                continue
            try:
                zn, _ = return_map(np.array([y, py]), E, pot, n)
            except (ValueError, RuntimeError):
                continue
            r = np.linalg.norm(zn - np.array([y, py]))
            if r < threshold:
                seeds.append((r, (y, py)))
    seeds.sort()
    found = [find_periodic(s, E, pot, n) for _, s in seeds[:max_seeds]]
    return dedupe([po for po in found if po is not None])

"""Angle-action variables of the Toda Hamiltonian as a toy potential: (x, p) <-> (theta, J), H(J), Omega(J).

    from todahh.toda_aa import TodaAA
    aa = TodaAA()                          # plain Toda; TodaAA(a, kappa) for the member kappa Phi_T(a x)
    E = aa.H(J); Om = aa.Omega(J)          # Hamiltonian and frequencies as functions of the actions
    z = aa.xp(theta, J)                    # phase-space point (x, y, p_x, p_y) at angles theta on torus J
    theta, J = aa.aa(z)                    # inverse map
    dz = aa.dxp_dJ(theta, J)               # d(x, p)/dJ at fixed theta (for torus mapping), shape (4, 2)

Method (todahh.toda_torus): H and Henon's integral I commute; the period lattice of their joint flow gives the
actions (cycle integrals of p.dq), dJ/d(E, I) exactly, the frequencies [Omega; Omega^I] = 2 pi V^-1, and the
angles as the combined flow from an origin z0. Nothing is fitted or splined.

Conventions (the ones every result in the project uses; docs/sections/method_checks.md):
  * Domain: the whole torus family at each energy, u = I / I_max(E) in (-1, 1), I_max = (1 + 8E)^{3/2} - 1
    (exact). u = +-1 are the two loop orbits, u = 0 the resonant torus (lattice degenerate there: |u| > ~1e-3).
  * Angle origin: theta = 0 at the torus's point on x = 0, p_y = 0, p_x > 0, y between the two loop centres.
    That surface is Lagrangian, so (theta, J) are canonical.
  * Basis (fast, slow): on u > 0 the canonical basis of toda_torus (Omega1 ~ 1, Omega2 > 0, J2 -> J1 at u -> 1).
    On u < 0 the same basis CONTINUED through u = 0, obtained exactly from the mirror symmetry
    M: (x, y, p_x, p_y) -> (-x, y, -p_x, p_y), which maps the torus at u to the torus at -u:
        J(-u) = (J1, J1 - J2)(u),   theta(M z) = (theta1 + theta2 + pi, -theta2)(z)  (mod 2 pi),
        Omega(-u) = (Omega1 + Omega2, -Omega2)(u).
    This is the basis of the stored grids (results/*rows*.pkl), so h_k computed with this class match them.
  * Member units: for kappa Phi_T(a x) the map is x = X/a, p = sqrt(kappa) P, so J = (sqrt(kappa)/a) J_T,
    H = kappa H_T, Omega = a sqrt(kappa) Omega_T. All public methods take and return member quantities.

Tested in tests/test_toda_aa.py (round trips, energy, Omega = dH/dJ, canonicity, agreement with stored tori).
"""
from functools import lru_cache

import numpy as np
from scipy.optimize import brentq

from .potentials import SQ3, phi_toda, henon_integral
from .toda_torus import TodaTorus, section_point

TWO_PI = 2 * np.pi


def i_max(E):
    """Maximum of Henon's integral on the energy surface H_T = E (attained on the loop orbits)."""
    return (1 + 8 * E) ** 1.5 - 1


def loop_centres(E):
    """y of the two loop orbits on x = 0, p_y = 0: roots of 2 e^{-2y} + e^{4y} = 3 sqrt(1 + 8E) (exact)."""
    f = lambda y: 2 * np.exp(-2 * y) + np.exp(4 * y) - 3 * np.sqrt(1 + 8 * E)
    return brentq(f, -3.0, 0.0, xtol=1e-15), brentq(f, 0.0, 3.0, xtol=1e-15)


def _line_I(E, y):
    return float(henon_integral(section_point(E, y, 0.0)))


def mirror(z):
    z = np.asarray(z, float)
    return np.array([-z[0], z[1], -z[2], z[3]])


class TodaAA:
    def __init__(self, a=1.0, kappa=1.0, cache=256):
        self.a, self.kappa = float(a), float(kappa)
        self.sJ = np.sqrt(self.kappa) / self.a              # J_member = sJ * J_Toda
        self._torus = lru_cache(maxsize=cache)(self._torus_EI)

    # ------------------------------------------------------------------ tori
    def _torus_EI(self, E, I):
        """Toda torus (Toda units) at energy E, integral I >= 0, canonical basis, origin on x = 0, p_y = 0."""
        ya, yb = loop_centres(E)
        y = brentq(lambda yy: _line_I(E, yy) - I, ya, yb, xtol=1e-15)
        return TodaTorus(section_point(E, y, 0.0))

    def torus_EI(self, E, I):
        """(torus at |I|, mirrored?) for Toda energy E and integral I."""
        return self._torus(round(float(E), 15), round(abs(float(I)), 15)), I < 0

    def EI_of_J(self, J, tol=1e-13, maxit=40):
        """Toda (E, I) of the torus with actions J (member units in, Toda units out). Newton on J(E, I) with the
        exact Jacobian dJ/d(E, I) = V^T / 2 pi."""
        Jt = np.asarray(J, float) / self.sJ
        if not 0 < Jt[1] < Jt[0]:
            raise ValueError("J outside the torus family (need 0 < J2 < J1)")
        u = 2 * Jt[1] / Jt[0] - 1                           # first guess: J2 / J1 runs ~ linearly 0 -> 1
        E = 1.05 * Jt[0]
        for _ in range(maxit):
            I = np.clip(u, -0.999, 0.999) * i_max(E)
            Jc, M = self._J_and_jac(E, I)
            r = Jc - Jt
            if np.abs(r).max() < tol * Jt[0]:
                return E, I
            dE, dI = np.linalg.solve(M, -r)
            E += dE
            u = (I + dI) / i_max(E)
        raise RuntimeError(f"EI_of_J did not converge (J = {J})")

    def _J_and_jac(self, E, I):
        T, m = self.torus_EI(E, I)
        J, M = T.J.copy(), T.dJdEI.copy()                  # rows k: (dJ_k/dE, dJ_k/dI)
        if m:                                               # J(-u) = (J1, J1 - J2); I -> -I flips the I column
            J = np.array([J[0], J[0] - J[1]])
            M = np.array([[M[0, 0], -M[0, 1]], [M[0, 0] - M[1, 0], -(M[0, 1] - M[1, 1])]])
        return J, M

    # ------------------------------------------------------------------ H, Omega
    def H(self, J):
        return self.kappa * self.EI_of_J(J)[0]

    def Omega(self, J):
        T, m = self.torus_EI(*self.EI_of_J(J))
        Om = T.Omega.copy()
        if m:
            Om = np.array([Om[0] + Om[1], -Om[1]])
        return self.a * np.sqrt(self.kappa) * Om

    def dOmega_dJ(self, J, h=1e-5):
        """Hessian d Omega_i / d J_j by central differences (symmetric to ~1e-6 when the tori are converged)."""
        J = np.asarray(J, float)
        D = np.empty((2, 2))
        for j in range(2):
            dJ = np.zeros(2); dJ[j] = h * J[0]
            D[:, j] = (self.Omega(J + dJ) - self.Omega(J - dJ)) / (2 * h * J[0])
        return D

    # ------------------------------------------------------------------ maps
    def xp(self, theta, J):
        """Phase-space point(s) at angles theta (shape (2,) or (2, n)) on torus J. Returns (4,) or (4, n),
        in member units (x, y, p_x, p_y)."""
        T, m = self.torus_EI(*self.EI_of_J(J))
        th = np.asarray(theta, float)
        th = th[:, None] if th.ndim == 1 else th
        if m:       # point at global angles theta on the u < 0 torus = M (point at theta_+ on the u > 0 torus)
            th = np.array([th[0] + th[1] - np.pi, -th[1]])
        Z = np.array([T.point(th[:, i]) for i in range(th.shape[1])]).T
        if m:
            Z = np.array([-Z[0], Z[1], -Z[2], Z[3]])
        Z = Z * np.array([1 / self.a, 1 / self.a, np.sqrt(self.kappa), np.sqrt(self.kappa)])[:, None]
        return Z[:, 0] if np.ndim(theta) == 1 else Z

    def aa(self, z, guess=(0.0, 0.0)):
        """(theta, J) of phase-space point z (member units)."""
        z = np.asarray(z, float) * np.array([self.a, self.a, 1 / np.sqrt(self.kappa), 1 / np.sqrt(self.kappa)])
        E = 0.5 * (z[2] ** 2 + z[3] ** 2) + phi_toda(z[0], z[1])
        I = float(henon_integral(z))
        T, m = self.torus_EI(E, I)
        if not m:
            th = T.angles_of(z, guess=guess)
            J = T.J
        else:
            g = np.asarray(guess, float)
            thp = T.angles_of(mirror(z), guess=(g[0] + g[1] - np.pi, -g[1]))
            th = np.mod([thp[0] + thp[1] + np.pi, -thp[1]], TWO_PI)
            J = np.array([T.J[0], T.J[0] - T.J[1]])
        return np.asarray(th), self.sJ * np.asarray(J)

    def dxp_dJ(self, theta, J, h=2e-5):
        """d z / d J at fixed theta, shape (4, 2) (or (4, 2, n) for theta of shape (2, n)). Canonical because the
        angle origin lies on a Lagrangian surface; central differences in J."""
        J = np.asarray(J, float)
        cols = []
        for j in range(2):
            dJ = np.zeros(2); dJ[j] = h * J[0]
            cols.append((self.xp(theta, J + dJ) - self.xp(theta, J - dJ)) / (2 * h * J[0]))
        return np.stack(cols, axis=1)

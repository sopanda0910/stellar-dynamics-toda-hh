"""Toda and Henon-Heiles potentials in the same (x, y) convention as
FrontiersPython/TodaSoS.py and HHSoS.py.

    Phi_HH   = (x^2 + y^2)/2 + x^2 y - y^3/3
    Phi_Toda = [e^{2y+2sqrt3 x} + e^{2y-2sqrt3 x} + e^{-4y}]/24 - 1/8

Expanding Phi_Toda to third order reproduces Phi_HH exactly, so
Delta = Phi_HH - Phi_Toda = O(r^4).

Phase-space points are arrays w = (x, y, px, py) whose trailing axis has
length 4, so everything here vectorises over leading axes.
"""
import numpy as np

SQ3 = np.sqrt(3.0)
E_ESCAPE_HH = 1.0 / 6.0  # HH saddle energy; Toda is bound at all E


# ---------------------------------------------------------------- Henon-Heiles
def phi_hh(x, y):
    return 0.5 * (x * x + y * y) + x * x * y - y ** 3 / 3.0


def force_hh(x, y):
    return -x * (1.0 + 2.0 * y), -y - x * x + y * y


# ------------------------------------------------------------------------ Toda
def _toda_exps(x, y):
    a = np.exp(2 * y + 2 * SQ3 * x)
    b = np.exp(2 * y - 2 * SQ3 * x)
    c = np.exp(-4 * y)
    return a, b, c


def phi_toda(x, y):
    a, b, c = _toda_exps(x, y)
    return (a + b + c) / 24.0 - 0.125


def force_toda(x, y):
    a, b, c = _toda_exps(x, y)
    fx = -SQ3 * (a - b) / 12.0
    fy = -(a + b - 2.0 * c) / 12.0
    return fx, fy


def henon_integral(w):
    """Henon's (1974) second integral of the 3-particle periodic Toda lattice,
    written in these reduced coordinates. Cubic in momenta. Conservation is
    checked in tests/test_potentials.py."""
    x, y, px, py = np.moveaxis(np.asarray(w, dtype=float), -1, 0)
    a, b, c = _toda_exps(x, y)
    return (8.0 * px * (px * px - 3.0 * py * py)
            + (px + SQ3 * py) * b
            + (px - SQ3 * py) * a
            - 2.0 * px * c)


# ------------------------------------------------------------------- shared
def delta_phi(x, y):
    """Perturbation Delta = Phi_HH - Phi_Toda (leading term is quartic)."""
    return phi_hh(x, y) - phi_toda(x, y)


def energy(w, phi):
    x, y, px, py = np.moveaxis(np.asarray(w, dtype=float), -1, 0)
    return 0.5 * (px * px + py * py) + phi(x, y)


def make_rhs(force):
    def rhs(t, w):
        fx, fy = force(w[0], w[1])
        return np.array([w[2], w[3], fx, fy])
    return rhs


POTENTIALS = {
    "toda": (phi_toda, force_toda),
    "hh": (phi_hh, force_hh),
}

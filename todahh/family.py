"""Potentials interpolating between Toda and Henon-Heiles.

Toda is a sum of three exponentials,  Phi_Toda = sum_j e^{u_j}/24 - 1/8,
u_j = d_j . (x, y),  d_1 = (2 sqrt3, 2), d_2 = (-2 sqrt3, 2), d_3 = (0, -4).

Two paths from Toda to HH:

 * truncation ("toda<N>"): replace e^u by its Taylor polynomial S_N(u) of
   order N.  N = 3 is exactly HH, N -> infinity is Toda. Force and Hessian use
   S_{N-1} and S_{N-2}.  Odd N have an escape saddle (like HH); even N are
   bounded (the leading term u^N is positive).
 * linear mixing ("mix<lam>"): Phi_lam = Phi_Toda + lam * Delta
   = (1 - lam) Phi_Toda + lam Phi_HH.  lam is the perturbation strength of
   the Toda -> HH perturbation theory, so this path is the natural one for
   comparing with resonance-overlap predictions.

Also: fractional Taylor order ("ord<s>", slides the next term in) and the
angular-harmonic split of Delta ("harm<l0>_<l3>_<l6>", todahh/harmonics.py).

`register(name)` adds a potential to POTENTIALS / HESSIANS so every tool
(fastint, grid, periodic, ...) can use it by name.
"""
import math

import numpy as np
from scipy.optimize import minimize_scalar

from .potentials import POTENTIALS, SQ3, phi_toda, force_toda, phi_hh, force_hh
from . import fastint

D = np.array([[2 * SQ3, 2.0], [-2 * SQ3, 2.0], [0.0, -4.0]])


def _S(u, m):
    """Taylor polynomial of e^u to order m (Horner)."""
    if m < 0:
        return np.zeros_like(u)
    out = np.ones_like(u) / math.factorial(m)
    for n in range(m - 1, -1, -1):
        out = out * u + 1.0 / math.factorial(n)
    return out


def truncated(N):
    def phi(x, y):
        return sum(_S(D[j, 0] * x + D[j, 1] * y, N) for j in range(3)) / 24.0 - 0.125

    def force(x, y):
        fx = fy = 0.0
        for j in range(3):
            s = _S(D[j, 0] * x + D[j, 1] * y, N - 1) / 24.0
            fx = fx - s * D[j, 0]
            fy = fy - s * D[j, 1]
        return fx, fy

    def hess(x, y):
        hxx = hxy = hyy = 0.0
        for j in range(3):
            s = _S(D[j, 0] * x + D[j, 1] * y, N - 2) / 24.0
            hxx = hxx + s * D[j, 0] ** 2
            hxy = hxy + s * D[j, 0] * D[j, 1]
            hyy = hyy + s * D[j, 1] ** 2
        return hxx, hxy, hyy
    return phi, force, hess


def mixed(lam):
    ht, hh = fastint.hessian_toda, fastint.hessian_hh

    def phi(x, y):
        return (1 - lam) * phi_toda(x, y) + lam * phi_hh(x, y)

    def force(x, y):
        a, b = force_toda(x, y), force_hh(x, y)
        return (1 - lam) * a[0] + lam * b[0], (1 - lam) * a[1] + lam * b[1]

    def hess(x, y):
        a, b = ht(x, y), hh(x, y)
        return tuple((1 - lam) * u + lam * v for u, v in zip(a, b))
    return phi, force, hess


def fractional(s):
    """Continuous Taylor order: Phi_s = Phi_N + f * P_{N+1}, N = floor(s),
    f = s - N (slides the next term in gradually; s = 3 is HH)."""
    N = int(np.floor(s + 1e-12))
    f = s - N
    a, b = truncated(N), truncated(N + 1)
    return tuple((lambda fa, fb: (lambda x, y: _lin(fa(x, y), fb(x, y), f)))(fa, fb)
                 for fa, fb in zip(a, b))


def _lin(u, v, f):
    if isinstance(u, tuple):
        return tuple((1 - f) * p + f * q for p, q in zip(u, v))
    return (1 - f) * u + f * v


def name_order(s):
    return f"ord{s:.2f}"


def name_trunc(N):
    return f"toda{N}"


def name_mix(lam):
    return f"mix{lam:.3f}"


def register(name):
    """Make potential `name` ('toda<N>', 'mix<lam>', 'ord<s>' or 'harm<l0>_<l3>_<l6>') available everywhere."""
    if name in POTENTIALS:
        return name
    if name.startswith("toda") and name[4:].isdigit():
        phi, force, hess = truncated(int(name[4:]))
    elif name.startswith("mix"):
        phi, force, hess = mixed(float(name[3:]))
    elif name.startswith("ord"):
        phi, force, hess = fractional(float(name[3:]))
    elif name.startswith("harm"):
        from .harmonics import harmonic
        phi, force, hess = harmonic(*map(float, name[4:].split("_")))
    else:
        raise KeyError(name)
    POTENTIALS[name] = (phi, force)
    fastint.HESSIANS[name] = hess
    return name


def escape_energy(name, y_max=3.0):
    """Lowest saddle energy on the +y axis (the potential's symmetry axis);
    inf if Phi(0, y) has no local maximum there (bounded potential)."""
    register(name)
    phi = POTENTIALS[name][0]
    y = np.linspace(1e-3, y_max, 30001)
    v = phi(0.0, y)
    i = np.nonzero((v[1:-1] > v[:-2]) & (v[1:-1] >= v[2:]))[0]
    if not len(i):
        return np.inf
    k = i[0] + 1
    r = minimize_scalar(lambda t: -phi(0.0, t), bounds=(y[k - 1], y[k + 1]), method="bounded")
    return float(phi(0.0, r.x))

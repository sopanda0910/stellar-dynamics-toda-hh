"""Angular-harmonic split of Delta = Phi_HH - Phi_Toda.

Jacobi-Anger on the three exponentials (directions at -90, 30, 150 deg, |d| = 4):
    Phi_Toda = (I_0(4r) - 1)/8 + (1/4) sum_{m>=1} I_{3m}(4r) cos(3m(theta + pi/2))
             = T0(r) + T3(r) sin 3theta + [m >= 2: cos 6theta, sin 9theta, ...]
    Phi_HH   = r^2/2 + (1/3) r^3 sin 3theta.
Channels of Delta:
    D0   = r^2/2 - T0(r)                    (central;   = -r^4/2 - 2r^6/9 - ...)
    D3   = (r^3/3 - T3(r)) sin 3theta       (m = 3;     = -r^5 sin3theta/3 - ...)
    Drest = -(m >= 6 part of Toda)          (= +r^6 cos6theta/45 + ...)
Family: Phi = Phi_Toda + l0 D0 + l3 D3 + l6 Drest; (1,1,1) is HH, (0,0,0) Toda.

T0 and T3 / r^3 are entire series in s = r^2:
    T0 = sum_{k>=1} 4^k s^k / (8 k!^2),   T3 = B(s) P3,
    B  = sum_{k>=0} 2^(2k+1) s^k / (k! (k+3)!),   P3 = 3x^2 y - y^3 = r^3 sin 3theta.
"""
import math

import numpy as np

from .potentials import phi_toda, force_toda, SQ3, _toda_exps

K = 30
_C0 = np.array([0.0] + [4.0**k / (8 * math.factorial(k) ** 2) for k in range(1, K)])
_C3 = np.array([2.0 ** (2 * k + 1) / (math.factorial(k) * math.factorial(k + 3)) for k in range(K)])


def _series(c, s):
    """f, f', f'' of sum c_k s^k (Horner)."""
    f = np.zeros_like(s) + c[-1]
    d1 = np.zeros_like(s)
    d2 = np.zeros_like(s)
    for a in c[-2::-1]:
        d2 = d2 * s + 2 * d1
        d1 = d1 * s + f
        f = f * s + a
    return f, d1, d2


def _hess_toda(x, y):
    a, b, c = _toda_exps(x, y)
    return (a + b) / 2.0, SQ3 * (a - b) / 6.0, (a + b + 4.0 * c) / 6.0


def _radial(c, x, y):
    """value, gradient, Hessian of g(s), s = x^2 + y^2."""
    s = x * x + y * y
    g, g1, g2 = _series(c, s)
    gx, gy = 2 * g1 * x, 2 * g1 * y
    hxx = 4 * g2 * x * x + 2 * g1
    hxy = 4 * g2 * x * y
    hyy = 4 * g2 * y * y + 2 * g1
    return g, (gx, gy), (hxx, hxy, hyy)


def _times_p3(rad, x, y):
    """value/grad/Hessian of B(s) * P3 given those of B."""
    B, (Bx, By), (Bxx, Bxy, Byy) = rad
    P = 3 * x * x * y - y**3
    Px, Py = 6 * x * y, 3 * x * x - 3 * y * y
    Pxx, Pxy, Pyy = 6 * y, 6 * x, -6 * y
    v = B * P
    g = (Bx * P + B * Px, By * P + B * Py)
    h = (Bxx * P + 2 * Bx * Px + B * Pxx,
         Bxy * P + Bx * Py + By * Px + B * Pxy,
         Byy * P + 2 * By * Py + B * Pyy)
    return v, g, h


def toda_parts(x, y):
    """(value, grad, hess) of T0, T3 sin3theta and the m >= 6 rest of Toda."""
    t0 = _radial(_C0, x, y)
    t3 = _times_p3(_radial(_C3, x, y), x, y)
    fx, fy = force_toda(x, y)
    full = (phi_toda(x, y), (-fx, -fy), _hess_toda(x, y))
    rest = tuple(tuple(a - b - c for a, b, c in zip(F, A, Bq)) if isinstance(F, tuple) else F - A - Bq
                 for F, A, Bq in zip(full, t0, t3))
    return full, t0, t3, rest


def channels(x, y):
    """(value, grad, hess) of D0, D3, Drest and of Phi_Toda."""
    full, t0, t3, rest = toda_parts(x, y)
    s = x * x + y * y
    P = 3 * x * x * y - y**3
    h0 = (s / 2, (x, y), (1.0 + 0 * x, 0 * x, 1.0 + 0 * x))
    h3 = (P / 3, (2 * x * y, x * x - y * y), (2 * y, 2 * x, -2 * y))

    def sub(a, b):
        return (a[0] - b[0], tuple(u - v for u, v in zip(a[1], b[1])), tuple(u - v for u, v in zip(a[2], b[2])))
    zero = (0 * x, (0 * x, 0 * x), (0 * x, 0 * x, 0 * x))
    return sub(h0, t0), sub(h3, t3), sub(zero, rest), full


_K_FAST = 18          # series terms in the integrator (exact to ~1e-15 for r < 1.2)
_C0f, _C3f = _C0[:_K_FAST], _C3[:_K_FAST]


def _horner(c, s, nd):
    f = np.zeros_like(s) + c[-1]
    d1 = np.zeros_like(s)
    d2 = np.zeros_like(s)
    for a in c[-2::-1]:
        if nd > 1:
            d2 = d2 * s + 2 * d1
        d1 = d1 * s + f
        f = f * s + a
    return f, d1, d2


def harmonic(l0, l3, l6):
    """Phi = Phi_Toda + l0 D0 + l3 D3 + l6 Drest
           = (1-l6) Toda + (l6-l0) T0 + (l6-l3) T3 + l0 r^2/2 + l3 P3/3."""
    aT, a0, a3 = 1 - l6, l6 - l0, l6 - l3

    def phi(x, y):
        s = x * x + y * y
        P = 3 * x * x * y - y**3
        v = l0 * s / 2 + l3 * P / 3
        if aT:
            v = v + aT * phi_toda(x, y)
        if a0:
            v = v + a0 * _horner(_C0f, s, 0)[0]
        if a3:
            v = v + a3 * _horner(_C3f, s, 0)[0] * P
        return v

    def force(x, y):
        s = x * x + y * y
        gx = l0 * x + l3 * 2 * x * y
        gy = l0 * y + l3 * (x * x - y * y)
        if aT:
            fx, fy = force_toda(x, y)
            gx = gx - aT * fx
            gy = gy - aT * fy
        if a0:
            g1 = 2 * a0 * _horner(_C0f, s, 1)[1]
            gx = gx + g1 * x
            gy = gy + g1 * y
        if a3:
            B, B1, _ = _horner(_C3f, s, 1)
            P = 3 * x * x * y - y**3
            gx = gx + a3 * (2 * B1 * x * P + B * 6 * x * y)
            gy = gy + a3 * (2 * B1 * y * P + B * (3 * x * x - 3 * y * y))
        return -gx, -gy

    def hess(x, y):
        s = x * x + y * y
        hxx = l0 + l3 * 2 * y
        hxy = l3 * 2 * x
        hyy = l0 - l3 * 2 * y
        if aT:
            a, b, c = _hess_toda(x, y)
            hxx, hxy, hyy = hxx + aT * a, hxy + aT * b, hyy + aT * c
        if a0:
            _, g1, g2 = _horner(_C0f, s, 2)
            hxx = hxx + a0 * (4 * g2 * x * x + 2 * g1)
            hxy = hxy + a0 * (4 * g2 * x * y)
            hyy = hyy + a0 * (4 * g2 * y * y + 2 * g1)
        if a3:
            B, B1, B2 = _horner(_C3f, s, 2)
            P = 3 * x * x * y - y**3
            Px, Py = 6 * x * y, 3 * x * x - 3 * y * y
            Bx, By = 2 * B1 * x, 2 * B1 * y
            hxx = hxx + a3 * ((4 * B2 * x * x + 2 * B1) * P + 2 * Bx * Px + B * 6 * y)
            hxy = hxy + a3 * (4 * B2 * x * y * P + Bx * Py + By * Px + B * 6 * x)
            hyy = hyy + a3 * ((4 * B2 * y * y + 2 * B1) * P + 2 * By * Py - B * 6 * y)
        return hxx, hxy, hyy
    return phi, force, hess


def name_harm(l0, l3, l6):
    return f"harm{l0:.3f}_{l3:.3f}_{l6:.3f}"

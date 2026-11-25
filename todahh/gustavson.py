"""Birkhoff-Gustavson normal form of Henon-Heiles (Gustavson 1966): the
standard perturbation theory about the harmonic oscillator, used as the
baseline that the Toda-based theory has to beat.

Complex coordinates (one pair per degree of freedom)
    z_j = (q_j - i p_j)/sqrt2,   w_j = (q_j + i p_j)/sqrt2,
    {z_j, w_j} = i,  so  {f, g} = i sum_j (df/dz_j dg/dw_j - df/dw_j dg/dz_j),
    H2 = z1 w1 + z2 w2   (both frequencies = 1: the 1:1-resonant oscillator).
{H2, z^a w^b} = i(|b| - |a|) z^a w^b, so the resonant (unremovable) monomials
are those with |a| = |b|.

Normalisation by successive Lie transforms: at each degree n = 3..N choose
W_n with {H2, W_n} = -(non-resonant part of H_n) and replace H by
exp(L_{W_n}) H, where L_W f = {f, W}. The normal form K commutes with H2, so
H2 in the *new* coordinates is an integral. Pulled back to the original
coordinates it is Gustavson's integral
    G = exp(-L_{W_3}) ... exp(-L_{W_N}) H2,
which we keep to total degree N (the order of the theory).

Polynomials are dicts {(a1, a2, b1, b2): coeff} in (z1, z2, w1, w2).
"""
from collections import defaultdict
from math import comb, sqrt

import numpy as np


# --------------------------------------------------------------- polynomials
def degree(m):
    return sum(m)


def add(*ps, scale=None):
    out = defaultdict(complex)
    for k, p in enumerate(ps):
        s = 1.0 if scale is None else scale[k]
        for m, c in p.items():
            out[m] += s * c
    return {m: c for m, c in out.items() if abs(c) > 1e-15}


def truncate(p, nmax):
    return {m: c for m, c in p.items() if degree(m) <= nmax}


def bracket(f, g, nmax):
    """{f, g} truncated at total degree nmax."""
    out = defaultdict(complex)
    for mf, cf in f.items():
        df = degree(mf)
        for mg, cg in g.items():
            if df + degree(mg) - 2 > nmax:
                continue
            for j in (0, 1):
                # df/dz_j * dg/dw_j
                a, b = mf[j], mg[2 + j]
                if a and b:
                    m = list(np.add(mf, mg)); m[j] -= 1; m[2 + j] -= 1
                    out[tuple(m)] += 1j * a * b * cf * cg
                # - df/dw_j * dg/dz_j
                a, b = mf[2 + j], mg[j]
                if a and b:
                    m = list(np.add(mf, mg)); m[2 + j] -= 1; m[j] -= 1
                    out[tuple(m)] -= 1j * a * b * cf * cg
    return {m: c for m, c in out.items() if abs(c) > 1e-15}


def lie_exp(f, W, nmax, sign=1.0):
    """exp(sign * L_W) f = f + s{f,W} + s^2/2 {{f,W},W} + ..., to degree nmax."""
    out = dict(f)
    term = dict(f)
    k = 1
    while True:
        term = bracket(term, W, nmax)
        if not term:
            break
        out = add(out, term, scale=[1.0, sign ** k / np.prod(range(1, k + 1))])
        k += 1
    return out


# --------------------------------------------------------- HH in (z, w)
def _lin(qcoef_z, qcoef_w):
    return qcoef_z, qcoef_w


def poly_from_qp(coeffs):
    """Polynomial in (z, w) from a polynomial in (q1, q2, p1, p2), given as
    {(e_q1, e_q2, e_p1, e_p2): coeff}."""
    s = 1 / sqrt(2)
    # q_j = (z_j + w_j)/sqrt2,  p_j = i (z_j - w_j)/sqrt2
    lin = {0: {(1, 0, 0, 0): s, (0, 0, 1, 0): s},
           1: {(0, 1, 0, 0): s, (0, 0, 0, 1): s},
           2: {(1, 0, 0, 0): 1j * s, (0, 0, 1, 0): -1j * s},
           3: {(0, 1, 0, 0): 1j * s, (0, 0, 0, 1): -1j * s}}

    def mul(p, q):
        out = defaultdict(complex)
        for m1, c1 in p.items():
            for m2, c2 in q.items():
                out[tuple(np.add(m1, m2))] += c1 * c2
        return dict(out)

    total = {}
    for e, c in coeffs.items():
        term = {(0, 0, 0, 0): complex(c)}
        for var, power in enumerate(e):
            for _ in range(power):
                term = mul(term, lin[var])
        total = add(total, term)
    return total


def hh_hamiltonian():
    # H = (q1^2 + q2^2 + p1^2 + p2^2)/2 + q1^2 q2 - q2^3/3, (q1, q2) = (x, y)
    return poly_from_qp({(2, 0, 0, 0): 0.5, (0, 2, 0, 0): 0.5, (0, 0, 2, 0): 0.5,
                         (0, 0, 0, 2): 0.5, (2, 1, 0, 0): 1.0, (0, 3, 0, 0): -1 / 3})


H2 = {(1, 0, 1, 0): 1.0 + 0j, (0, 1, 0, 1): 1.0 + 0j}


def normal_form(H, N):
    """Lie-transform normalisation to degree N. Returns (K, [W_3..W_N])."""
    K = truncate(H, N)
    Ws = []
    for n in range(3, N + 1):
        Hn = {m: c for m, c in K.items() if degree(m) == n}
        W = {}
        for m, c in Hn.items():
            k = (m[2] + m[3]) - (m[0] + m[1])     # {H2, m} = i k m
            if k != 0:
                W[m] = -c / (1j * k)
        Ws.append(W)
        if W:
            K = lie_exp(K, W, N)
    return K, Ws


def gustavson_integral(N, H=None):
    """Gustavson's integral G (degree <= N) in the original (z, w)."""
    H = hh_hamiltonian() if H is None else H
    _, Ws = normal_form(H, N)
    G = dict(H2)
    for W in reversed(Ws):
        if W:
            G = lie_exp(G, W, N, sign=-1.0)
    return G


class PolyEval:
    """Fast vectorised evaluation of a (z, w) polynomial at points (x, y, px, py)."""

    def __init__(self, p):
        self.m = np.array(list(p.keys()), int)
        self.c = np.array(list(p.values()), complex)
        self.nmax = self.m.max()

    def __call__(self, w):
        x, y, px, py = np.moveaxis(np.asarray(w, float), -1, 0)
        s = 1 / sqrt(2)
        v = [s * (x - 1j * px), s * (y - 1j * py), s * (x + 1j * px), s * (y + 1j * py)]
        pw = [np.stack([vv ** k for k in range(self.nmax + 1)]) for vv in v]
        out = np.zeros(np.shape(x), complex)
        for m, c in zip(self.m, self.c):
            out += c * pw[0][m[0]] * pw[1][m[1]] * pw[2][m[2]] * pw[3][m[3]]
        return out.real

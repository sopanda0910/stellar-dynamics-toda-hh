"""Phase 2: Toda tori from the period lattice of the commuting (H, I) flows.
These are the checks proposed in toda.pdf."""
import numpy as np
import pytest

from todahh.toda_torus import (TodaTorus, torus_on_section, section_point_EI,
                               flow_hi, x_h, grad_i)
from todahh.potentials import henon_integral
from todahh.freq import naff
from todahh.orbits import integrate

E = 1 / 12


@pytest.fixture(scope="module")
def torus():
    return torus_on_section(E, 0.25, 0.05)


def test_involution():
    z = np.array([0.1, -0.2, 0.3, 0.15])
    g, xh = grad_i(z), x_h(z)
    h = 1e-6
    fd = [(henon_integral(z + h * e) - henon_integral(z - h * e)) / (2 * h) for e in np.eye(4)]
    assert np.allclose(g, fd, atol=1e-8)
    assert abs(-xh[2] * g[2] - xh[3] * g[3] - xh[0] * g[0] - xh[1] * g[1]) < 1e-14


def test_lattice_closes(torus):
    for T, S in torus.V.T:
        z, _ = flow_hi(torus.z0, T, S)
        assert np.linalg.norm(z - torus.z0) < 1e-9


def test_check1_finite_differences(torus):
    """dJ/d(E,I) = V^T/2pi against finite differences of J between neighbouring
    tori. (The note's Omega_i = 2 dE/(J_i+ - J_i-) is NOT Omega: at fixed I
    both actions move; Omega comes from inverting the full Jacobian.)"""
    d = 1e-4
    fd = np.zeros((2, 2))
    for c, (de, di) in enumerate([(d, 0), (0, d)]):
        Tp = TodaTorus(section_point_EI(E + de, torus.I + di, 0.25, 0.05), ref=torus)
        Tm = TodaTorus(section_point_EI(E - de, torus.I - di, 0.25, 0.05), ref=torus)
        fd[:, c] = (Tp.J - Tm.J) / (2 * d)
    assert np.allclose(fd, torus.dJdEI, rtol=1e-5, atol=1e-7)
    assert np.allclose(np.linalg.inv(fd)[0], torus.Omega, rtol=1e-5)


def test_check1_naff_lines_are_integer_combinations(torus):
    sol = integrate(torus.z0, 1000.0, pot="toda", n_out=20001, section=False)
    fr, _ = naff(sol.y[0] + 1j * sol.y[2], sol.t[1] - sol.t[0], n_freq=4)
    ks = [(a, b) for a in range(-4, 5) for b in range(-4, 5)]
    for w in fr:
        err = min(abs(a * torus.Omega[0] + b * torus.Omega[1] - w) for a, b in ks)
        assert err < 1e-6


def test_check2_angles_are_straight_lines(torus):
    ts = np.linspace(0, 15, 7)
    th = np.unwrap(np.array([torus.angles_of(flow_hi(torus.z0, t, 0.0)[0],
                                             guess=np.mod(torus.Omega * t, 2 * np.pi) + 0.2)
                             for t in ts]), axis=0)
    slope = np.polyfit(ts, th, 1)[0]
    assert np.allclose(slope, torus.Omega, rtol=1e-8)


def test_lattice_complete_on_line_orbit_torus():
    """Regression: on HH-section points at the stable triple orbit the
    long-return search used to return an index-2 sublattice (cell area 2.55
    instead of 1.28), which mislabels the resonant harmonic."""
    from todahh.potentials import phi_hh
    pc = np.sqrt(2 * E) / 2
    dets = []
    for dp in (-0.01, 0.0, 0.002):
        py = pc + dp
        z = np.array([0.0, 0.0, np.sqrt(2 * E - py * py), py])
        dets.append(abs(np.linalg.det(TodaTorus(z).V)))
    assert np.allclose(dets, 1.2761, atol=2e-3)


def test_lattice_complete_near_resonance():
    """Near the fully resonant I=0 torus all near-returns are multiples of
    one periodic orbit; the lattice must still be the full one (same cell
    area as a generic torus nearby)."""
    a = torus_on_section(E, -0.09, 0.0)   # I ~ +0.03
    b = torus_on_section(E, -0.05, 0.0)   # I ~ +0.28
    assert abs(abs(np.linalg.det(a.V)) - abs(np.linalg.det(b.V))) < 0.01
    assert abs(a.Omega[1]) < 0.005 and abs(a.Omega[0] - 1.055) < 0.01

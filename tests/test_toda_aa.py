"""Tests of todahh.toda_aa.TodaAA: the Toda toy potential's angle-action maps (x, p) <-> (theta, J), H(J), Omega(J).

Each test builds a few tori (~1 s each)."""
import pickle
from pathlib import Path

import numpy as np
import pytest

from todahh.toda_aa import TodaAA, i_max
from todahh.potentials import phi_toda, henon_integral

ROOT = Path(__file__).resolve().parents[1]
ROWS = pickle.loads((ROOT / "results" / "resonance_rows.pkl").read_bytes())      # plain Toda, continued basis
ROW = sorted(ROWS, key=lambda r: r["E_T"])[10]


def stored(u):
    return min(ROW["rows"], key=lambda t: abs(t["u"] - u))


@pytest.fixture(scope="module")
def aa():
    return TodaAA()


@pytest.mark.parametrize("u", [0.485, -0.485, 0.9, -0.2])
def test_H_Omega_match_stored_tori(aa, u):
    """J -> (E, Omega) reproduces the independently built, continued stored tori on both sides of u = 0."""
    t = stored(u)
    assert aa.H(t["J"]) == pytest.approx(ROW["E_T"], abs=1e-11)
    assert np.allclose(aa.Omega(t["J"]), t["Om"], atol=1e-9)


@pytest.mark.parametrize("u", [0.485, -0.485])
def test_round_trip_and_energy(aa, u):
    J = np.asarray(stored(u)["J"])
    E = aa.H(J)
    for th in ([0.3, 1.1], [4.0, 5.5], [2.2, 0.1]):
        z = aa.xp(np.array(th), J)
        assert 0.5 * (z[2] ** 2 + z[3] ** 2) + phi_toda(z[0], z[1]) == pytest.approx(E, abs=1e-11)
        th2, J2 = aa.aa(z, guess=th)
        assert np.allclose(J2, J, atol=1e-11)
        d = (th2 - np.array(th) + np.pi) % (2 * np.pi) - np.pi
        assert np.abs(d).max() < 1e-8


def test_origin_convention(aa):
    """theta = 0 lies on x = 0, p_y = 0, p_x > 0 on BOTH sides of u = 0 (the pi shift of the mirror is right)."""
    for u in (0.485, -0.485):
        z = aa.xp(np.zeros(2), stored(u)["J"])
        assert abs(z[0]) < 1e-10 and abs(z[3]) < 1e-10 and z[2] > 0
        assert np.sign(henon_integral(z)) == np.sign(u)


def test_omega_is_dH_dJ(aa):
    J = np.asarray(stored(0.485)["J"])
    h = 1e-5 * J[0]
    g = [(aa.H(J + h * e) - aa.H(J - h * e)) / (2 * h) for e in np.eye(2)]
    assert np.allclose(g, aa.Omega(J), atol=1e-7)


def test_continuity_across_u0(aa):
    """Omega and J are continuous through the resonant torus in the global (continued) basis."""
    Jp, Jm = np.asarray(stored(0.05)["J"]), np.asarray(stored(-0.05)["J"])
    Op, Om = aa.Omega(Jp), aa.Omega(Jm)
    assert abs(Op[0] - Om[0]) < 0.02 and abs(Op[1] + Om[1]) < 1e-9 and abs(Op[1]) < 0.02


@pytest.mark.parametrize("u", [0.485, -0.485])
def test_canonical(aa, u):
    """Poisson brackets of (theta(z), J(z)) are canonical (finite differences of the inverse map)."""
    J0 = np.asarray(stored(u)["J"])
    th0 = np.array([0.7, 2.0])
    z = aa.xp(th0, J0)
    S = np.block([[np.zeros((2, 2)), np.eye(2)], [-np.eye(2), np.zeros((2, 2))]])
    D = np.zeros((4, 4)); h = 1e-5
    for j in range(4):
        dz = np.zeros(4); dz[j] = h
        tp, Jp = aa.aa(z + dz, guess=th0); tm, Jm = aa.aa(z - dz, guess=th0)
        D[:, j] = np.concatenate([(tp - tm + np.pi) % (2 * np.pi) - np.pi, Jp - Jm]) / (2 * h)
    assert np.abs(D @ S @ D.T - S).max() < 1e-5


def test_member_scaling():
    """kappa Phi_T(a x): x = X/a, p = sqrt(kappa) P, J = (sqrt(kappa)/a) J_T, H = kappa H_T, Omega = a sqrt(kappa) Omega_T."""
    a, k = 1.2, 0.5
    m, t = TodaAA(a, k), TodaAA()
    JT = np.asarray(stored(0.485)["J"])
    Jm = np.sqrt(k) / a * JT
    assert m.H(Jm) == pytest.approx(k * t.H(JT), abs=1e-12)
    assert np.allclose(m.Omega(Jm), a * np.sqrt(k) * t.Omega(JT), atol=1e-10)
    z = m.xp(np.array([0.4, 1.3]), Jm)
    assert 0.5 * (z[2] ** 2 + z[3] ** 2) + k * phi_toda(a * z[0], a * z[1]) == pytest.approx(m.H(Jm), abs=1e-11)


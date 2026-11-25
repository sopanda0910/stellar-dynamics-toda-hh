"""Potentials between Toda and HH (todahh/family.py)."""
import numpy as np
import pytest

from todahh.family import register, escape_energy
from todahh.potentials import POTENTIALS, phi_hh, force_hh, phi_toda
from todahh import fastint

rng = np.random.default_rng(0)
X, Y = rng.normal(size=(2, 40)) * 0.4


def test_truncation_endpoints():
    register("toda3"); register("toda30")
    assert np.allclose(POTENTIALS["toda3"][0](X, Y), phi_hh(X, Y), atol=1e-14)
    assert np.allclose(POTENTIALS["toda3"][1](X, Y), force_hh(X, Y), atol=1e-14)
    assert np.allclose(POTENTIALS["toda30"][0](X, Y), phi_toda(X, Y), atol=1e-13)


@pytest.mark.parametrize("name", ["toda5", "toda6", "mix0.300"])
def test_force_and_hessian(name):
    register(name)
    phi, f = POTENTIALS[name]
    h = 1e-6
    fx, fy = f(X, Y)
    assert np.allclose(fx, -(phi(X + h, Y) - phi(X - h, Y)) / (2 * h), atol=1e-8)
    assert np.allclose(fy, -(phi(X, Y + h) - phi(X, Y - h)) / (2 * h), atol=1e-8)
    hxx, hxy, hyy = fastint.HESSIANS[name](X, Y)
    assert np.allclose(hxx, -(f(X + h, Y)[0] - f(X - h, Y)[0]) / (2 * h), atol=1e-7)
    assert np.allclose(hxy, -(f(X, Y + h)[0] - f(X, Y - h)[0]) / (2 * h), atol=1e-7)
    assert np.allclose(hyy, -(f(X, Y + h)[1] - f(X, Y - h)[1]) / (2 * h), atol=1e-7)


def test_escape_energies():
    assert abs(escape_energy("toda3") - 1 / 6) < 1e-9
    assert escape_energy("toda4") == np.inf
    assert escape_energy("toda5") > 1 / 6
    assert escape_energy("mix0.500") == np.inf

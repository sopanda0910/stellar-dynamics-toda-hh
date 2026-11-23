import numpy as np
import pytest

from todahh import (phi_hh, phi_toda, force_toda, force_hh, henon_integral,
                    energy, integrate, start_on_x0, delta_phi)


def num_grad(phi, x, y, h=1e-6):
    return ((phi(x + h, y) - phi(x - h, y)) / (2 * h),
            (phi(x, y + h) - phi(x, y - h)) / (2 * h))


@pytest.mark.parametrize("phi,force", [(phi_toda, force_toda), (phi_hh, force_hh)])
def test_force_is_minus_grad(phi, force):
    rng = np.random.default_rng(0)
    for x, y in rng.uniform(-0.4, 0.4, size=(20, 2)):
        gx, gy = num_grad(phi, x, y)
        fx, fy = force(x, y)
        assert fx == pytest.approx(-gx, abs=1e-8)
        assert fy == pytest.approx(-gy, abs=1e-8)


def test_toda_reduces_to_hh_at_cubic_order():
    # Delta should scale as r^4: halving r divides it by ~16
    for ang in np.linspace(0, 2 * np.pi, 7, endpoint=False):
        r = 1e-2
        d1 = delta_phi(r * np.cos(ang), r * np.sin(ang))
        d2 = delta_phi(0.5 * r * np.cos(ang), 0.5 * r * np.sin(ang))
        assert d1 / d2 == pytest.approx(16.0, rel=1e-2)


def test_energy_and_henon_integral_conserved():
    E = 0.1
    w0 = start_on_x0(E, 0.1, 0.05, phi_toda)
    sol = integrate(w0, 200.0, pot="toda", n_out=2000, section=False)
    w = sol.y.T
    I = henon_integral(w)
    assert np.ptp(energy(w, phi_toda)) < 1e-9
    assert np.ptp(I) < 1e-8 * max(1.0, np.abs(I).max())

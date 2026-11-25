import numpy as np

from todahh.family import register
from todahh.potentials import POTENTIALS, phi_hh, phi_toda
from todahh.fastint import HESSIANS
from todahh.harmonics import channels, name_harm

rng = np.random.default_rng(1)
X, Y = rng.uniform(-0.7, 0.7, (2, 200))


def test_endpoints():
    for lam, ref in (((0, 0, 0), phi_toda), ((1, 1, 1), phi_hh)):
        n = register(name_harm(*lam))
        assert np.allclose(POTENTIALS[n][0](X, Y), ref(X, Y), atol=1e-12)


def test_channel_harmonics():
    """D0 is central, D3 is pure sin 3theta, Drest has no m = 0 or 3 part."""
    r, th = 0.55, np.linspace(0, 2 * np.pi, 720, endpoint=False)
    d0, d3, dr, _ = channels(r * np.cos(th), r * np.sin(th))
    assert np.ptp(d0[0]) < 1e-12
    c3 = 2 * np.mean(d3[0] * np.sin(3 * th))
    assert np.allclose(d3[0], c3 * np.sin(3 * th), atol=1e-12)
    assert abs(np.mean(dr[0])) < 1e-12 and abs(np.mean(dr[0] * np.sin(3 * th))) < 1e-12
    assert abs(np.mean(dr[0] * np.cos(6 * th))) > 1e-5
    # small-r leading terms: D0 ~ -r^4/2, D3 ~ -r^5/3 sin3theta
    assert np.isclose(d0[0][0], -r**4 / 2 - 2 * r**6 / 9, rtol=0.02)


def test_force_hessian_fd():
    n = register(name_harm(0.3, 0.7, 0.5))
    phi, force = POTENTIALS[n]
    hess = HESSIANS[n]
    h = 1e-6
    fx, fy = force(X, Y)
    assert np.allclose(-fx, (phi(X + h, Y) - phi(X - h, Y)) / (2 * h), atol=1e-7)
    assert np.allclose(-fy, (phi(X, Y + h) - phi(X, Y - h)) / (2 * h), atol=1e-7)
    hxx, hxy, hyy = hess(X, Y)
    assert np.allclose(hxx, -(force(X + h, Y)[0] - force(X - h, Y)[0]) / (2 * h), atol=1e-6)
    assert np.allclose(hxy, -(force(X, Y + h)[0] - force(X, Y - h)[0]) / (2 * h), atol=1e-6)
    assert np.allclose(hyy, -(force(X, Y + h)[1] - force(X, Y - h)[1]) / (2 * h), atol=1e-6)

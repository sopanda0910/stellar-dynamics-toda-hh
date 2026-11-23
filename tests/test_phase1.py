import numpy as np
import pytest

from todahh import phi_hh, phi_toda, start_on_x0
from todahh import fastint
from todahh.freq import naff, frequency_diffusion
from todahh.periodic import find_periodic, return_map


def test_naff_recovers_frequencies_beyond_fft_resolution():
    dt, n = 0.05, 4000
    t = np.arange(n) * dt
    f = 1.0 * np.exp(1j * 1.2345678 * t) + 0.3 * np.exp(-1j * 0.7654321 * t)
    freqs, amps = naff(f, dt, n_freq=2)
    assert freqs[0] == pytest.approx(1.2345678, abs=1e-8)
    assert freqs[1] == pytest.approx(-0.7654321, abs=1e-7)
    assert abs(amps[0]) == pytest.approx(1.0, rel=1e-5)


def test_fastint_conserves_energy_and_matches_scipy_section():
    E = 0.1
    w0 = start_on_x0(E, 0.1, 0.05, phi_hh)
    r = fastint.run(w0[None], 200.0, pot="hh", dt=0.01, tangent=False, record_sos=True)
    assert r["dE"].max() < 1e-9
    # first section crossing must agree with the return map (DOP853, 1e-12)
    z1, _ = return_map(np.array([w0[1], w0[3]]), E, "hh", n=1)
    _, _, ys, pys = r["sos"]
    assert ys[0] == pytest.approx(z1[0], abs=1e-7)
    assert pys[0] == pytest.approx(z1[1], abs=1e-7)


def test_toda_is_regular_and_hh_has_known_chaotic_orbit():
    E = 1 / 8
    regular = start_on_x0(E, 0.2, 0.0, phi_toda)
    # HH E=1/8: seed chosen deep inside the chaotic sea (all 8 grid neighbours chaotic)
    chaotic = start_on_x0(E, 0.2187, -0.3792, phi_hh)
    rt = fastint.run(regular[None], 1000.0, pot="toda")
    rh = fastint.run(chaotic[None], 1000.0, pot="hh")
    assert rt["sali_min"][0] > 1e-4
    assert rh["sali_min"][0] < 1e-8
    # finite-time mLCE of a regular orbit decays ~ ln(t)/t (0.005 at t=1000);
    # the chaotic one converges to ~0.05, so the ratio grows with t
    assert rh["mlce"][0] > 5 * rt["mlce"][0]
    assert rh["mlce"][0] > 0.03


def test_hh_loop_orbit_is_stable_periodic():
    po = find_periodic([0.25, 0.0], 1 / 12, "hh", n=1)
    assert po is not None
    assert po.stable
    assert po.residue == pytest.approx(0.3383, abs=2e-3)


def test_frequency_diffusion_separates_regular_from_chaotic():
    E = 1 / 8
    reg = frequency_diffusion(start_on_x0(E, 0.3, 0.0, phi_hh), 1000.0, "hh")
    cha = frequency_diffusion(start_on_x0(E, 0.2187, -0.3792, phi_hh), 1000.0, "hh")
    assert reg < -5
    assert cha > -4


def test_continuation_follows_loop_family():
    from todahh.periodic import continue_family
    po = find_periodic([0.25, 0.0], 1 / 12, "hh", n=1)
    fam = continue_family(po, [0.09, 0.10])
    assert len(fam) == 3
    assert fam[-1].stable
    assert fam[-1].residue > fam[0].residue  # loop residue grows with E (fig: periodic_families_hh)

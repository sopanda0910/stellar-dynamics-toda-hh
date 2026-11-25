"""First-order Toda actions at a phase-space point.

For the Toda torus through z (angles theta = 0 at z), Delta = sum_k h_k e^{ik.theta}.
The first-order Lie transform removing the non-resonant part of Delta gives
the improved actions
    J' = J + sum_{k != 0} k h_k / (k . Omega)        (evaluated at theta = 0),
which are conserved by HH to O(Delta^2) away from resonances. In the canonical
(fast, slow) basis the triple-orbit resonance is K = (0, 3): it does not enter
J1', so J1' is the action conserved by the first-order (0,3)-resonant normal
form.

Also returns the zeroth-order quantities (J, Omega, I, h_0).
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh.toda_torus import TodaTorus  # noqa: E402

N_FOURIER = 32


def first_order(z, n=N_FOURIER, kmax=None, scale=None):
    """scale = (a, kappa): use the integrable member kappa Phi_T(a x) as the
    reference (scripts/structural_toda.py). In rescaled variables
    X = a x, P = p / sqrt(kappa) HH is Toda + Delta'', Delta'' = Phi_HH(X/a)/kappa - Phi_T(X);
    actions/frequencies are returned in those Toda units (integral spreads,
    which are ratios, are unaffected)."""
    z = np.asarray(z, float)
    fn = None
    if scale is not None:
        a, k = scale
        z = np.array([a * z[0], a * z[1], z[2] / np.sqrt(k), z[3] / np.sqrt(k)])
        from todahh.potentials import phi_hh, phi_toda
        fn = lambda X, Y: phi_hh(X / a, Y / a) / k - phi_toda(X, Y)
    T = TodaTorus(z)
    c, k1, k2 = T.fourier(fn=fn, n=n)
    K1, K2 = np.meshgrid(k1, k2, indexing="ij")
    den = K1 * T.Omega[0] + K2 * T.Omega[1]
    use = (K1 != 0) | (K2 != 0)
    if kmax is not None:
        use &= (np.abs(K1) <= kmax) & (np.abs(K2) <= kmax)
    # drop the Nyquist row/column (no conjugate partner)
    use &= (np.abs(K1) < n // 2) & (np.abs(K2) < n // 2)
    with np.errstate(divide="ignore", invalid="ignore"):
        w = np.where(use, c / den, 0)
    # k1 = 0 terms (e.g. the (0,3) resonance, den = 0 exactly at I = 0) do not
    # enter J1'; J2' diverges on the resonance, as it should
    dJ1 = np.where(K1 != 0, K1 * w, 0).sum().real
    dJ2 = np.where(K2 != 0, K2 * w, 0).sum().real
    dJ = np.array([dJ1, dJ2])
    return dict(J=T.J, dJ=dJ, Om=T.Omega, OmI=T.OmegaI, I=T.I, ET=T.E, h0=c[0, 0].real,
                mind=np.abs(den[use & (K1 != 0)]).min())

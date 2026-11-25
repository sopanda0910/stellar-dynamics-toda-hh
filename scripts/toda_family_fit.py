"""Best integrable Toda-family potential for HH at each energy, without
requiring the Taylor coefficients to match.

T_{a,kappa}(x) = kappa * Phi_T(a x) is integrable for every a, kappa > 0
(Toda with rescaled space, time and energy). For HH at energy E the orbits
fill the allowed region {Phi_HH < E} uniformly in area (microcanonical
measure projected on configuration space), so the natural 'structural' fit is

    min_{a, kappa, c}  < (Phi_HH - kappa Phi_T(a x) - c)^2 >_{Phi_HH < E}.

Reported: the fitted (a, kappa), the rms mismatch relative to E for the fit
and for plain Toda (a = kappa = 1), the induced Taylor coefficients
(omega^2 = kappa a^2, cubic kappa a^3 vs HH's 1, quartic kappa a^4 / 2 vs HH's 0),
the equivalent Toda energy (E - c)/kappa, and the zeroth-order loop rotation
number of the fitted member (= Toda's at that energy) against HH's.

Writes results/toda_family_fit.txt
"""
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh.potentials import phi_hh, phi_toda  # noqa: E402

ENERGIES = [0.03, 0.05, 1 / 12, 0.105, 0.125, 0.145, 0.163]
# Toda loop rotation number vs Toda energy (results/twist_test.txt, toda_loop_highE.txt)
TODA_RHO = np.array([[0.03, 0.0355], [0.05, 0.0551], [1 / 12, 0.0828], [0.105, 0.0982], [0.125, 0.1109],
                     [0.15, 0.1253], [0.163, 0.1321], [0.25, 0.1700], [0.5, 0.2363], [1, 0.3006],
                     [2, 0.3559], [4, 0.3992], [8, 0.4313]])
HH_RHO = {0.03: 0.0694, 0.05: 0.1159, 1 / 12: 0.1976, 0.105: 0.2576, 0.125: 0.3246, 0.145: 0.4322}


def region(E, n=500):
    x, y = np.meshgrid(np.linspace(-1, 1, n), np.linspace(-0.6, 1.0, n))
    m = (phi_hh(x, y) < E) & (x * x + y * y < 1.0)
    return x[m], y[m]


def main():
    rows = []
    for E in ENERGIES:
        x, y = region(E)
        V = phi_hh(x, y)

        def res(p):
            a, k, c = p
            return (V - k * phi_toda(a * x, a * y) - c) / E

        r0 = np.sqrt(np.mean(res([1, 1, 0]) ** 2))
        c0 = np.mean(V - phi_toda(x, y))
        r0c = np.sqrt(np.mean(res([1, 1, c0]) ** 2))
        sol = least_squares(res, [1.0, 1.0, 0.0])
        a, k, c = sol.x
        r1 = np.sqrt(np.mean(sol.fun ** 2))
        ET = (E - c) / k
        rho = np.interp(ET, TODA_RHO[:, 0], TODA_RHO[:, 1])
        hh = HH_RHO.get(E, np.nan)
        rows.append((E, a, k, c, r0c, r1, k * a * a, k * a ** 3, k * a ** 4 / 2, ET, rho, hh))
        print(f"E={E:.4f}: best a={a:.4f} kappa={k:.4f} c={c:+.5f} | rms mismatch/E: Toda {r0c:.4f} -> fit {r1:.4f} "
              f"| omega^2={k * a * a:.3f} cubic x{k * a ** 3:.3f} quartic {k * a ** 4 / 2:.3f} (HH 0) "
              f"| as Toda at E_T={ET:.4f}: rho_loop {rho:.4f} (HH {hh:.4f})", flush=True)
    np.savetxt(ROOT / "results" / "toda_family_fit.txt", np.array(rows), fmt="%.6g",
               header="E a kappa c rms_toda rms_fit omega2 cubic_ratio quartic_coeff E_Toda_equiv rho_loop_fit rho_loop_HH")


if __name__ == "__main__":
    main()

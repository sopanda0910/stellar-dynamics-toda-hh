"""Option C: choose the integrable Toda member that makes first-order
perturbation theory most accurate, instead of the one closest in potential.

Reference T(x) = kappa Phi_T(a x). In Toda units (X = a x, P = p/sqrt(kappa))
HH = Toda + Delta'',  Delta'' = Phi_HH(X/a)/kappa - Phi_T(X).
First order removes the non-resonant oscillating part of Delta'' with the
generator w = sum h_k e^{ik.theta}/(i k.Omega); the tori are deformed by
    J' - J = sum_{k != 0} k h_k e^{ik.theta} / (k.Omega),
and the error of first-order theory is second order in this deformation. The
figure of merit is its rms relative to the fast action,
    D = < sqrt( sum_{k nonres} |k|^2 |h_k|^2 / (k.Omega)^2 ) / J_1 >_tori ,
over tori spread across the energy surface (u = I/I_max in +-[0.2, 0.9],
resonant divisors |k.Omega| < 0.02 Omega_1 excluded).

Parametrisation: Toda energy eps (tori are built once per eps) and a; kappa
then follows from matching the HH energy E on average,
    E = kappa (eps - <Phi_T>) + <Phi_HH(X/a)>    (torus averages).
Also reported for each optimum: the potential-mismatch optimum
(results/toda_family_fit.txt) evaluated with the same D, and plain Toda.

Writes results/deformation_fit.txt (same columns as toda_family_fit.txt for
use by scripts/structural_toda.py --fit deformation_fit.txt)
"""
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize_scalar

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from resonances import line_I, loop_centres  # noqa: E402
from todahh.potentials import phi_hh, phi_toda  # noqa: E402
from todahh.toda_torus import TodaTorus, section_point  # noqa: E402

ENERGIES = [0.03, 0.05, 1 / 12, 0.105, 0.125, 0.145, 0.163]
US = np.array([-0.9, -0.7, -0.5, -0.3, 0.3, 0.5, 0.7, 0.9])
N = 32
FAM = {round(r[0], 5): r for r in np.loadtxt(ROOT / "results" / "toda_family_fit.txt")}


def torus_set(eps):
    """Angle grids, frequencies, actions of tori at Toda energy eps."""
    ya, yb, Imax = loop_centres(eps)
    out = []
    for u in US:
        try:
            y = brentq(lambda yy: line_I(eps, yy) - u * Imax, ya, yb, xtol=1e-13)
            T = TodaTorus(section_point(eps, y, 0.0))
            out.append(dict(u=u, Z=T.grid(N)[:2], Om=T.Omega, J=T.J))
        except Exception:
            continue
    return eps, out


K = np.fft.fftfreq(N, 1.0 / N).astype(int)
K1, K2 = np.meshgrid(K, K, indexing="ij")
NYQ = (np.abs(K1) < N // 2) & (np.abs(K2) < N // 2)


def merit(E, eps, tori, a):
    """(D, kappa) for member a at Toda energy eps."""
    mH = np.mean([phi_hh(t["Z"][0] / a, t["Z"][1] / a).mean() for t in tori])
    mT = np.mean([phi_toda(t["Z"][0], t["Z"][1]).mean() for t in tori])
    kappa = (E - mH) / (eps - mT)
    if kappa <= 0:
        return np.inf, kappa
    Ds = []
    for t in tori:
        f = phi_hh(t["Z"][0] / a, t["Z"][1] / a) / kappa - phi_toda(t["Z"][0], t["Z"][1])
        c = np.fft.fft2(f) / N ** 2
        div = K1 * t["Om"][0] + K2 * t["Om"][1]
        use = NYQ & ((K1 != 0) | (K2 != 0)) & (np.abs(div) > 0.02 * t["Om"][0])
        k2n = K1 ** 2 + K2 ** 2
        Ds.append(np.sqrt((k2n[use] * np.abs(c[use]) ** 2 / div[use] ** 2).sum()) / t["J"][0])
    return float(np.mean(Ds)), kappa


def main():
    eps_all = sorted({round(FAM[round(E, 5)][9] * f, 5) for E in ENERGIES for f in (0.6, 0.75, 0.9, 1.0, 1.15, 1.35, 1.6)})
    with Pool(14) as pool:
        sets = dict(pool.map(torus_set, eps_all, chunksize=1))
    rows = []
    for E in ENERGIES:
        fam = FAM[round(E, 5)]
        eps_list = [e for e in eps_all if any(abs(e - fam[9] * f) < 1e-5 for f in (0.6, 0.75, 0.9, 1.0, 1.15, 1.35, 1.6))]
        best = (np.inf, None)
        for eps in eps_list:
            tori = sets[eps]
            if len(tori) < 6:
                continue
            r = minimize_scalar(lambda a: merit(E, eps, tori, a)[0], bounds=(0.8, 2.2), method="bounded",
                                options={"xatol": 1e-3})
            D, kap = merit(E, eps, tori, r.x)
            print(f"E={E:.4f} eps={eps:.4f}: best a={r.x:.4f} kappa={kap:.4f} D={D:.3e}", flush=True)
            if D < best[0]:
                best = (D, (eps, r.x, kap))
        eps, a, kap = best[1]
        # reference points evaluated with the same merit: potential-fit member, plain Toda
        e_pf = min(sets, key=lambda e: abs(e - fam[9]))
        D_pf = merit(E, e_pf, sets[e_pf], fam[1])[0]
        rows.append((E, a, kap, E - kap * eps, best[0], D_pf, kap * a * a, kap * a ** 3, kap * a ** 4 / 2, eps))
        print(f"==> E={E:.4f}: deformation-optimal a={a:.4f} kappa={kap:.4f} (eps={eps:.4f}) D={best[0]:.3e} | "
              f"potential-fit member D={D_pf:.3e} (a={fam[1]:.4f}, kappa={fam[2]:.4f})", flush=True)
    np.savetxt(ROOT / "results" / "deformation_fit.txt", np.array(rows), fmt="%.6g",
               header="E a kappa c D_opt D_potentialfit omega2 cubic_ratio quartic_coeff E_Toda_equiv")


if __name__ == "__main__":
    main()

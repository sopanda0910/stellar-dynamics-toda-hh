"""Is the per-energy structural reference one integrable Hamiltonian?

The structural member kappa(E) Phi_T(a(E) x) + c(E) is fitted on each energy shell.
Let (a, kappa, c) vary smoothly with E and define E(z) implicitly by
    Psi(z, E) = p^2/2 + kappa(E) Phi_T(a(E) x) + c(E) - E = 0.
dPsi/dE = -P(x),   P(x) = 1 - c'(E) - kappa'(E) Phi_T(a x) - a'(E) kappa (x . grad Phi_T)(a x).
If P > 0 on every shell {Psi(., E) = 0}, E(z) is a smooth single-valued function;
its level sets are the members' energy shells, each foliated by that member's
(Lagrangian) invariant tori. Functions constant on the leaves of a Lagrangian
foliation Poisson-commute, so
    H_ref(z) = E(z)
is an exactly integrable Hamiltonian on all of phase space (second integral:
the member's Henon integral). grad E = grad H_m / P, so H_ref's flow is the
member's flow slowed by 1/P(x): same tori, same actions, same frequency RATIOS
(rotation numbers, residues, resonance locations); absolute frequencies scale by
1/<P>, and first-order averages are reweighted by P on each torus. The size of
the difference between the per-shell and single-Hamiltonian theories is set by
the variation of P over a shell.

Reported per energy: min P over the shell (> 0 needed), <P> and std(P)/<P>
(uniform weight over the shell's allowed region, i.e. the microcanonical
measure), from smooth fits a(E), kappa(E), c(E) to all fitted members.

Writes results/single_hamiltonian.txt
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from chirikov_dense import ENERGIES_D, OLD, fit_member  # noqa: E402
from todahh.potentials import phi_toda, force_toda  # noqa: E402


def members():
    pts = {round(k, 5): tuple(v[1:4]) for k, v in OLD.items()}
    for E in ENERGIES_D:
        k = round(E, 5)
        if k not in pts:
            pts[k] = tuple(fit_member(E))
    E = np.array(sorted(pts))
    P = np.array([pts[e] for e in E])
    return E, P


def main():
    E, P = members()
    fits = [np.polyfit(E, P[:, i], 3) for i in range(3)]
    resid = [np.max(np.abs(np.polyval(f, E) - P[:, i])) for i, f in enumerate(fits)]
    print("smooth fits a(E), kappa(E), c(E): max residual", np.round(resid, 5))
    rows = []
    for e in np.linspace(E.min(), E.max(), 15):
        a, k, c = (np.polyval(f, e) for f in fits)
        da, dk, dc = (np.polyval(np.polyder(f), e) for f in fits)
        x, y = np.meshgrid(np.linspace(-1.2, 1.2, 600), np.linspace(-1.2, 1.2, 600))
        X, Y = a * x, a * y
        V = k * phi_toda(X, Y)
        m = V + c <= e                                   # the member's shell, projected on configuration space
        fx, fy = force_toda(X, Y)
        Pf = 1 - dc - dk * phi_toda(X, Y) - da * k * (-(X * fx + Y * fy)) / a
        Pm = Pf[m]
        rows.append((e, a, k, c, da, dk, dc, Pm.min(), Pm.mean(), Pm.std() / Pm.mean()))
        print(f"E={e:.4f}: a={a:.3f} kappa={k:.3f} c={c:+.4f}  a'={da:+.2f} kappa'={dk:+.2f} c'={dc:+.3f} | "
              f"P min {Pm.min():.3f}  <P> {Pm.mean():.3f}  std/<P> {Pm.std() / Pm.mean():.3f}", flush=True)
    np.savetxt(ROOT / "results" / "single_hamiltonian.txt", np.array(rows), fmt="%.6g",
               header="E a kappa c da/dE dkappa/dE dc/dE P_min P_mean P_std_rel")


if __name__ == "__main__":
    main()

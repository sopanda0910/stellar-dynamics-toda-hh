"""Table of Toda actions J(E_T, I) for evaluating Toda-based integrals at any
phase-space point (scripts/compare_integrals.py).

For each Toda energy E_T, tori are built along the p_y = 0 line of the x=0
section; I is normalised by its maximum (the loop orbits), u = I / I_max(E_T),
and J_1, J_2 (basis continued from the I_max end, as in toda_actions.py) are
stored on a uniform u grid.

Writes results/toda_J_table.npz
"""
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize_scalar

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from todahh.potentials import phi_toda, henon_integral  # noqa: E402
from todahh.toda_torus import torus_on_section, section_point  # noqa: E402
from toda_actions import continue_bases  # noqa: E402

E_T = np.round(np.geomspace(0.02, 0.65, 26), 5)
N_Y = 70
U = np.linspace(-1, 1, 201)


def y_bounds(E):
    f = lambda y: phi_toda(0.0, y) - E
    return brentq(f, -3, 0), brentq(f, 0, 3)


def I_max(E):
    """Max of I on the p_y = 0 line (the clockwise loop orbit)."""
    y0, y1 = y_bounds(E)
    r = minimize_scalar(lambda y: -henon_integral(section_point(E, y, 0.0)),
                        bounds=(0.0, y1 * 0.999), method="bounded",
                        options={"xatol": 1e-10})
    return -r.fun


def one(args):
    E, y = args
    try:
        T = torus_on_section(E, y, 0.0)
        return dict(I=T.I, J=T.J, Om=T.Omega, OmI=T.OmegaI, V=T.V, ok=True)
    except Exception:
        return dict(ok=False)


def main():
    J1 = np.full((len(E_T), len(U)), np.nan)
    J2 = np.full_like(J1, np.nan)
    Imax = np.array([I_max(E) for E in E_T])
    with Pool(12) as pool:
        for a, E in enumerate(E_T):
            y0, y1 = y_bounds(E)
            ys = np.linspace(y0, y1, N_Y + 2)[1:-1]
            rows = [r for r in pool.map(one, [(E, y) for y in ys]) if r["ok"]]
            rows = continue_bases(rows)
            I = np.array([r["I"] for r in rows]) / Imax[a]
            J = np.array([r["J"] for r in rows])
            o = np.argsort(I)
            I, J = I[o], J[o]
            # tori are visited twice (both sides of the loop centre): average duplicates
            J1[a] = np.interp(U, I, J[:, 0])
            J2[a] = np.interp(U, I, J[:, 1])
            print(f"E_T={E:.4f}: {len(rows)} tori, I_max={Imax[a]:.4f}, "
                  f"J1 in [{J[:, 0].min():.4f}, {J[:, 0].max():.4f}]", flush=True)
    np.savez(ROOT / "results" / "toda_J_table.npz", E_T=E_T, U=U, Imax=Imax, J1=J1, J2=J2)


if __name__ == "__main__":
    main()

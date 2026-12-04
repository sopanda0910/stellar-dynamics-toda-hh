"""Perturbation theory about the 'structurally fitted' Toda member.

For each HH energy E, scripts/toda_family_fit.py picks the integrable member
T(x) = kappa Phi_T(a x) that best matches HH over the allowed region
(Taylor coefficients NOT required to match). Rescaling
    x = X / a,  p = sqrt(kappa) P,  tau = a sqrt(kappa) t
turns HH into exactly
    H'' = P^2/2 + Phi_T(X) + Delta''(X),   Delta'' = Phi_HH(X/a)/kappa - Phi_T(X),
at Toda-unit energy E'' = E / kappa. Rotation numbers and residues are
invariant under the rescaling; periods scale as T_HH = T'' / (a sqrt kappa).
So the whole Toda first-order machinery (scripts/resonances.py) and the
second-order average (scripts/second_order.py) run unchanged with Delta''.

Predictions compared with HH, plain Toda (a = kappa = 1) and the oscillator
normal form: loop rotation number, stable/unstable triple-orbit residues,
period of the stable triple orbit, 1/5 loop-chain width.

Writes results/structural_rows.pkl, results/structural_toda.txt
"""
import pickle
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from resonances import ENERGIES, U, K1_MAX, K2_MAX, N_FFT, line_I, loop_centres, analyse, load_rows_file, SUF7# noqa: E402
from second_order import Grid2, rho_loop, triple_prediction  # noqa: E402
from todahh.potentials import phi_hh, phi_toda  # noqa: E402
from todahh.toda_torus import TodaTorus, section_point  # noqa: E402

# --fit deformation_fit.txt : use another choice of member (a, kappa, c); output gets a suffix
_args = sys.argv[1:]
FIT_FILE = _args[_args.index("--fit") + 1] if "--fit" in _args else "toda_family_fit.txt"
TAG = "" if FIT_FILE == "toda_family_fit.txt" else "_" + Path(FIT_FILE).stem
FIT = {round(r[0], 5): r for r in np.loadtxt(ROOT / "results" / FIT_FILE)}


def params(E):
    r = FIT[round(E, 5)]
    return r[1], r[2], r[3]        # a, kappa, c


def rows_s(E):
    a, k, c = params(E)
    E2, c2 = E / k, c / k
    span = max(0.004, 0.08 * E2)
    return E2 - c2 + span * np.linspace(-0.6, 0.6, 6)


def row(args):
    """All tori of one Toda-energy row, with Fourier coefficients of Delta''."""
    E, E_T = args
    a, k, _ = params(E)
    fn = lambda X, Y: phi_hh(X / a, Y / a) / k - phi_toda(X, Y)
    ya, yb, Imax = loop_centres(E_T)
    out, prev = [], None
    for u0 in U[::-1]:
        for u in (u0, u0 + 2e-3, u0 - 2e-3, u0 + 5e-3):
            try:
                y = brentq(lambda yy: line_I(E_T, yy) - u * Imax, ya, yb, xtol=1e-14)
                T = TodaTorus(section_point(E_T, y, 0.0), ref=prev)
                break
            except (RuntimeError, np.linalg.LinAlgError, ValueError):
                continue
        else:
            return dict(E=E, E_T=E_T, Imax=Imax, rows=None)
        prev = T
        cc, _, _ = T.fourier(fn=fn, n=N_FFT)
        k1 = np.arange(-K1_MAX, K1_MAX + 1)
        k2 = np.arange(-K2_MAX, K2_MAX + 1)
        out.append(dict(u=u, I=T.I, J=T.J, Om=T.Omega, OmI=T.OmegaI, h=cc[np.ix_(k1 % N_FFT, k2 % N_FFT)]))
    print(f"row E={E:.4f} E_T={E_T:.5f} done", flush=True)
    return dict(E=E, E_T=E_T, Imax=Imax, rows=out[::-1])


def chain_gap(a_res, E2, K):
    """Width in rotation-number units of chain K, from the first-order analysis."""
    us, Ob = a_res["us"], a_res["Ob"]
    rho = Ob[:, 1] / Ob.sum(1)
    s = Ob @ np.array(K)
    for r in a_res["res"]:
        if tuple(r["k"]) in (tuple(K), (K[0], K[0] - K[1])) and r["u"] > 0:
            i = np.searchsorted(us, r["u"])
            d = np.gradient(rho, us)[i] / np.gradient(s, us)[i]
            return 4 * np.sqrt(2 * abs(r["G"]) * r["hK"]) * abs(d), r["u"]
    return np.nan, np.nan


def main():
    cache = ROOT / "results" / f"structural_rows{TAG}.pkl"
    if SUF7 and not TAG:
        out = load_rows_file("structural_rows.pkl")      # --k7: the same tori with k1 <= 7 harmonics
    elif cache.exists() and "--recompute" not in sys.argv:
        out = pickle.loads(cache.read_bytes())
    else:
        tasks = [(E, ET) for E in ENERGIES for ET in rows_s(E)]
        with Pool(14) as pool:
            out = pool.map(row, tasks, chunksize=1)
        cache.write_bytes(pickle.dumps(out))
    table = []
    for E in ENERGIES:
        a, k, c = params(E)
        rows = sorted([o for o in out if abs(o["E"] - E) < 1e-9 and o["rows"] is not None], key=lambda r: r["E_T"])
        if len(rows) < 4:
            print(f"E={E}: only {len(rows)} rows built, skipped"); continue
        E2 = E / k
        res = analyse(E2, rows)
        g2 = Grid2(rows, keep_k1_zero=False, u_min=-0.97)
        gl = Grid2(rows)
        # zeroth order (bare member, no h0) lies outside the band of tori built around
        # E'' - c''; it is the Toda value at that energy (results/toda_family_fit.txt)
        loop = [FIT[round(E, 5)][10] if TAG == "" else np.nan] + [rho_loop(gl, E2, o) for o in (1, 2)]
        tri = {o: triple_prediction(g2, E2, o) for o in (1, 2)}
        Om1 = g2.freqs(g2.ET_on(E2, 0.0, 1), 0.0, 1)[0]
        T_HH = 2 * np.pi / Om1 / (a * np.sqrt(k))
        gap, u15 = chain_gap(res, E2, (1, -4)) if E >= 0.1 else (np.nan, np.nan)
        rho1, rho2 = tri[1][1], tri[2][1]
        row_ = (E, a, k, *loop, rho1, np.sin(np.pi * rho1) ** 2, -np.sinh(np.pi * rho1) ** 2,
                rho2, np.sin(np.pi * rho2) ** 2, T_HH, gap, u15)
        table.append(row_)
        print(f"E={E:.4f} (a={a:.3f}, kappa={k:.3f}): loop rho 0th {loop[0]:.4f} 1st {loop[1]:.4f} 2nd {loop[2]:.4f} | "
              f"triple 1st: rho={rho1:.4f} R_s={row_[7]:.4f} R_u={row_[8]:.4f}; 2nd: R_s={row_[10]:.4f} | "
              f"T_stab={T_HH:.3f} | 1/5 gap {gap:.2e}", flush=True)
    np.savetxt(ROOT / "results" / f"structural_toda{TAG}{SUF7}.txt", np.array(table), fmt="%.6g",
               header="E a kappa rho_loop_0 rho_loop_1 rho_loop_2 rho_tri_1 Rs_1 Ru_1 rho_tri_2 Rs_2 T_stab_HHunits "
                      "gap15 u15")


if __name__ == "__main__":
    main()

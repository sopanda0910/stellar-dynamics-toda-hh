"""Sensitivity of the structural-member results to the fitted (a, kappa).

The structural reference T = kappa Phi_T(a x) is fitted separately at each
energy (scripts/toda_family_fit.py). Here a and kappa are perturbed by +-5%
one at a time at E = 1/12, 0.105, 0.125 (the constant c is re-fitted for each
member), and every first-order prediction is recomputed exactly as in
scripts/structural_toda.py and scripts/chirikov_overlap.py:
loop rotation number, stable / unstable triple residues, stable-triple period,
1/5 chain width, Chirikov overlap (all resonances, and triple + 1/5 only),
plus the rms potential mismatch of the member.

Writes results/sensitivity_rows.pkl, results/sensitivity_members.txt
"""
import pickle
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from resonances import U, K1_MAX, K2_MAX, N_FFT, line_I, loop_centres, analyse  # noqa: E402
from second_order import Grid2, rho_loop, triple_prediction  # noqa: E402
from structural_toda import chain_gap  # noqa: E402
from chirikov_overlap import zones, overlap  # noqa: E402
from toda_family_fit import region  # noqa: E402
from todahh.potentials import phi_hh, phi_toda  # noqa: E402
from todahh.toda_torus import TodaTorus, section_point  # noqa: E402

ENERGIES = [1 / 12, 0.105, 0.125]
STEPS = [(0, 0), (+0.05, 0), (-0.05, 0), (0, +0.05), (0, -0.05)]
FIT = {round(r[0], 5): r for r in np.loadtxt(ROOT / "results" / "toda_family_fit.txt")}


def member(E, da, dk):
    a0, k0 = FIT[round(E, 5)][1], FIT[round(E, 5)][2]
    a, k = a0 * (1 + da), k0 * (1 + dk)
    x, y = region(E)
    D = phi_hh(x, y) - k * phi_toda(a * x, a * y)
    c = D.mean()
    rms = np.sqrt(np.mean((D - c) ** 2)) / E
    return a, k, c, rms


def rows_m(E, a, k, c):
    E2, c2 = E / k, c / k
    span = max(0.004, 0.08 * E2)
    return E2 - c2 + span * np.linspace(-0.6, 0.6, 6)


def row(args):
    key, E, a, k, E_T = args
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
            return dict(key=key, E_T=E_T, Imax=Imax, rows=None)
        prev = T
        cc, _, _ = T.fourier(fn=fn, n=N_FFT)
        k1 = np.arange(-K1_MAX, K1_MAX + 1)
        k2 = np.arange(-K2_MAX, K2_MAX + 1)
        out.append(dict(u=u, I=T.I, J=T.J, Om=T.Omega, OmI=T.OmegaI, h=cc[np.ix_(k1 % N_FFT, k2 % N_FFT)]))
    return dict(key=key, E_T=E_T, Imax=Imax, rows=out[::-1])


def main():
    members = {}
    for E in ENERGIES:
        for da, dk in STEPS:
            members[(round(E, 5), da, dk)] = member(E, da, dk)
    cache = ROOT / "results" / "sensitivity_rows.pkl"
    if cache.exists():
        out = pickle.loads(cache.read_bytes())
    else:
        tasks = [(key, key[0], a, k, ET) for key, (a, k, c, _) in members.items()
                 for ET in rows_m(key[0], a, k, c)]
        with Pool(14) as pool:
            out = pool.map(row, tasks, chunksize=1)
        cache.write_bytes(pickle.dumps(out))
    table = []
    for key, (a, k, c, rms) in members.items():
        E = key[0]
        rs = sorted([o for o in out if o["key"] == key and o["rows"] is not None], key=lambda r: r["E_T"])
        if len(rs) < 4:
            print(key, "too few rows"); continue
        E2 = E / k
        res = analyse(E2, rs)
        loop = rho_loop(Grid2(rs), E2, 1)
        g2 = Grid2(rs, keep_k1_zero=False, u_min=-0.97)
        G, rho, _ = triple_prediction(g2, E2, 1)
        Om1 = g2.freqs(g2.ET_on(E2, 0.0, 1), 0.0, 1)[0]
        T = 2 * np.pi / Om1 / (a * np.sqrt(k))
        gap, _ = chain_gap(res, E2, (1, -4)) if E > 0.1 else (np.nan, np.nan)
        z, rl = zones(res)
        s_max, _, s_main = overlap(z, rl)
        row_ = (E, key[1], key[2], a, k, rms, loop, np.sin(np.pi * rho) ** 2, -np.sinh(np.pi * rho) ** 2, T, gap,
                s_max, s_main)
        table.append(row_)
        print(f"E={E:.4f} da={key[1]:+.2f} dk={key[2]:+.2f}: rms/E={rms:.4f} loop rho={loop:.4f} R_s={row_[7]:.4f} "
              f"R_u={row_[8]:.4f} T={T:.3f} gap15={gap:.2e} s_max={s_max:.2f} s_main={s_main:.2f}", flush=True)
    np.savetxt(ROOT / "results" / "sensitivity_members.txt", np.array(table), fmt="%.6g",
               header="E da dkappa a kappa rms_over_E rho_loop R_s R_u T_stab gap15 s_max s_main")


if __name__ == "__main__":
    main()

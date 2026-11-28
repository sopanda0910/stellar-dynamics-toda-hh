"""Structural-Toda-member tori with fast harmonics up to k1 = 7.

results/structural_rows.pkl keeps k1 <= 3 (K1_MAX in resonances.py). But HH - Toda is quartic and
higher in the coordinates, so the member harmonics h_{k1,k2} peak at k1 = 4 and only fall off past
k1 ~ 6 (e.g. E = 0.105, u = 0: max|h_k1| = 3.4e-4, 6.6e-5, 1.7e-3, 2.8e-3, 5.3e-4, 5.8e-4, 1.1e-4
for k1 = 1..7). Second-order chain amplitudes need these.

Same tori as structural_toda.py (same E_T rows, same u grid, same continuation), for the layer
energies only. Each torus gets "h" (k1 <= 3, unchanged) and "h7" (k1 = -7..7, k2 = -30..30).
Writes results/structural_rows_k7.pkl
"""
import pickle
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from resonances import U, K1_MAX, K2_MAX, line_I, loop_centres  # noqa: E402
from structural_toda import params, rows_s  # noqa: E402
from todahh.potentials import phi_hh, phi_toda  # noqa: E402
from todahh.toda_torus import TodaTorus, section_point  # noqa: E402

K1_BIG = 7
N_FFT = 64
LAYER_ENERGIES = [1 / 12, 0.105, 0.125]


def row(args):
    E, E_T = args
    a, k, _ = params(E)
    fn = lambda X, Y: phi_hh(X / a, Y / a) / k - phi_toda(X, Y)
    ya, yb, Imax = loop_centres(E_T)
    out, prev = [], None
    k2 = np.arange(-K2_MAX, K2_MAX + 1)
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
        k1s, k1b = np.arange(-K1_MAX, K1_MAX + 1), np.arange(-K1_BIG, K1_BIG + 1)
        out.append(dict(u=u, I=T.I, J=T.J, Om=T.Omega, OmI=T.OmegaI,
                        h=cc[np.ix_(k1s % N_FFT, k2 % N_FFT)], h7=cc[np.ix_(k1b % N_FFT, k2 % N_FFT)]))
    print(f"row E={E:.4f} E_T={E_T:.5f} done", flush=True)
    return dict(E=E, E_T=E_T, Imax=Imax, rows=out[::-1])


def main():
    tasks = [(E, ET) for E in LAYER_ENERGIES for ET in rows_s(E)]
    with Pool(min(14, len(tasks))) as pool:
        out = pool.map(row, tasks, chunksize=1)
    (ROOT / "results" / "structural_rows_k7.pkl").write_bytes(pickle.dumps(out))
    # consistency with the stored k1 <= 3 rows
    old = pickle.loads((ROOT / "results" / "structural_rows.pkl").read_bytes())
    for o in out:
        m = [r for r in old if abs(r["E"] - o["E"]) < 1e-9 and abs(r["E_T"] - o["E_T"]) < 1e-12]
        if m and m[0]["rows"] and o["rows"]:
            d = max(np.abs(t["h"] - s["h"]).max() for t, s in zip(o["rows"], m[0]["rows"]))
            print(f"E={o['E']:.4f} E_T={o['E_T']:.5f}: max |h - stored h| = {d:.1e}")


if __name__ == "__main__":
    main()

"""Add k1 <= 7 member harmonics ("h7") to stored torus rows, without recomputing the tori.

Each stored node (E_T, u) is rebuilt from its own stored data: the start point z0 is the point of the torus on
x = 0, p_y = 0 (as when it was built), and the period lattice is V = 2 pi B^-1 from the stored frequencies
B = [Omega; Omega^I], polished by Gauss-Newton. So the basis, its continuation in u and the angle origin are
exactly those of the stored rows (including the mirror-repaired nodes), and no lattice search is run.
Then Delta'' is Fourier-analysed on the 64 x 64 angle grid for k1 = -7..7, k2 = -30..30.

Checks, per node: J from the rebuilt torus vs the stored J, and the recomputed k1 <= 3 harmonics vs the stored
"h" (this also checks the member parameters a, kappa used for Delta''). For E = 1/12, 0.105, 0.125 the result is
also compared with the independently built results/structural_rows_k7.pkl.

Writes
  results/structural_rows_k7.pkl   all six energies of structural_rows.pkl (0.03, 0.05, 1/12, 0.105, 0.125, 0.145)
  results/dense_rows_k7.pkl        the ten extra energies of results/dense_rows.pkl (chirikov_dense.py)
  results/resonance_rows_k7.pkl    plain Toda (a = kappa = 1, Delta = Phi_HH - Phi_T) of results/resonance_rows.pkl
Usage: python scripts/rows_k7.py
"""
import pickle
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from resonances import U, K2_MAX, line_I, loop_centres  # noqa: E402
from todahh.potentials import phi_hh, phi_toda  # noqa: E402
from todahh.toda_torus import TodaTorus, section_point, _refine  # noqa: E402

N_FFT, K1_BIG, K1_OLD = 64, 7, 3
FIT = {round(r[0], 5): r for r in np.loadtxt(ROOT / "results" / "toda_family_fit.txt")}


def member(E):
    """(a, kappa) of the structural member at E: the fitted table, else the same least-squares fit
    chirikov_dense.py used for its extra energies."""
    k = round(E, 5)
    if k in FIT:
        return FIT[k][1], FIT[k][2]
    from chirikov_dense import fit_member
    a, kap, _ = fit_member(E)
    return a, kap


def rebuild(E_T, t):
    ya, yb, Imax = loop_centres(E_T)
    y = brentq(lambda yy: line_I(E_T, yy) - t["u"] * Imax, ya, yb, xtol=1e-14)
    z0 = section_point(E_T, y, 0.0)
    B = np.array([[t["Om"][0], t["OmI"][0]], [t["Om"][1], t["OmI"][1]]])
    V = 2 * np.pi * np.linalg.inv(B)
    cols = []
    for T0, S0 in V.T:
        T, S, res = _refine(z0, T0, S0)
        cols.append((T, S))
    T = object.__new__(TodaTorus)
    T.z0 = z0
    T.E = E_T
    T.set_basis(np.array(cols).T)
    return T


def do_row(args):
    E, r, ak = args
    a, kap = member(E) if ak is None else ak
    fn = lambda X, Y: phi_hh(X / a, Y / a) / kap - phi_toda(X, Y)
    k2 = np.arange(-K2_MAX, K2_MAX + 1)
    kb, ko = np.arange(-K1_BIG, K1_BIG + 1), np.arange(-K1_OLD, K1_OLD + 1)
    rows, eJ, eh = [], 0.0, 0.0
    for t in r["rows"]:
        T = rebuild(r["E_T"], t)
        cc, _, _ = T.fourier(fn=fn, n=N_FFT)
        h7 = cc[np.ix_(kb % N_FFT, k2 % N_FFT)]
        h3 = cc[np.ix_(ko % N_FFT, k2 % N_FFT)]
        eJ = max(eJ, float(np.abs(T.J - np.asarray(t["J"])).max() / np.abs(t["J"]).max()))
        eh = max(eh, float(np.abs(h3 - t["h"]).max() / np.abs(t["h"]).max()))
        rows.append(dict(t, h7=h7))
    print(f"E={E:.4f} E_T={r['E_T']:.5f} member a={a:.4f}: J vs stored {eJ:.1e}, h(k1<=3) vs stored {eh:.1e}", flush=True)
    return dict(r, rows=rows), eJ, eh


def main():
    struct = pickle.loads((ROOT / "results" / "structural_rows.pkl").read_bytes())
    dense = pickle.loads((ROOT / "results" / "dense_rows.pkl").read_bytes())
    toda = pickle.loads((ROOT / "results" / "resonance_rows.pkl").read_bytes())
    tasks = ([(r["E"], r, None) for r in struct] + [(r["key"][0], r, None) for r in dense] +
             [(-1.0, r, (1.0, 1.0)) for r in toda])
    with Pool(14) as pool:
        out = pool.map(do_row, tasks, chunksize=1)
    ns, nd = len(struct), len(dense)
    parts = {"structural": out[:ns], "dense": out[ns:ns + nd], "plain Toda": out[ns + nd:]}
    for lab, o in parts.items():
        print(f"{lab:10s}: max J err {max(x[1] for x in o):.1e}, max h err {max(x[2] for x in o):.1e}")
    s_out, d_out, t_out = ([x[0] for x in o] for o in parts.values())
    old = pickle.loads((ROOT / "results" / "structural_rows_k7.pkl").read_bytes())
    for o in old:
        m = [s for s in s_out if abs(s["E"] - o["E"]) < 1e-9 and abs(s["E_T"] - o["E_T"]) < 1e-12]
        if m:
            d = max(np.abs(a["h7"] - b["h7"]).max() / np.abs(b["h7"]).max() for a, b in zip(m[0]["rows"], o["rows"]))
            print(f"vs existing structural_rows_k7 E={o['E']:.4f} E_T={o['E_T']:.5f}: max rel |h7 diff| {d:.1e}")
    import shutil
    shutil.copy(ROOT / "results" / "structural_rows_k7.pkl", ROOT / "results" / "structural_rows_k7_3E.pkl.bak")
    (ROOT / "results" / "structural_rows_k7.pkl").write_bytes(pickle.dumps(s_out))
    (ROOT / "results" / "dense_rows_k7.pkl").write_bytes(pickle.dumps(d_out))
    (ROOT / "results" / "resonance_rows_k7.pkl").write_bytes(pickle.dumps(t_out))


if __name__ == "__main__":
    main()

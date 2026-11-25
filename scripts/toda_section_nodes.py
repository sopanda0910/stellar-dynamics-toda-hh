"""Zeroth- and first-order Toda actions on a node grid over the HH x=0 section
at each comparison energy (for scripts/compare_integrals.py).

Nodes: N_COL columns in y spanning the allowed range, each with N_ROW points
in p_y spanning [-p_max(y), p_max(y)] (p_x >= 0 from the HH energy), so the
nodes reach the zero-velocity boundary. Plus N_TEST random points that are
not nodes, to measure the interpolation error.

Each node builds an exact Toda torus (todahh.toda_torus.TodaTorus) and its
Fourier coefficients h_k (scripts/toda_first_order.py).  Columns of v / tv:
J1 J2 dJ1 dJ2 Om1 Om2 I E_T h0 min|k.Om|(k1!=0); J1' = J1 + dJ1.

Usage:  python scripts/toda_section_nodes.py [nproc] [--struct]
        (--struct: reference = structurally fitted Toda member, writes results/toda_nodes_struct_E*.npz)
          (multiprocessing pool, default 10)
Runtime: ~54 min for all five energies (process pool) -- the outputs are cached;
do not recompute unless the node grid or first_order() changes.

Writes results/toda_nodes_E*.npz
"""
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from todahh.potentials import phi_hh  # noqa: E402
from toda_first_order import first_order  # noqa: E402

ENERGIES = [1 / 12, 0.105, 0.125, 0.145, 0.163]
N_COL, N_ROW, N_TEST = 55, 39, 150


def y_range(E):
    f = lambda y: phi_hh(0.0, y) - E
    return brentq(f, -1.0, 0.0), brentq(f, 0.0, 1.0)


def hh_z(E, y, py):
    ke = max(2 * (E - phi_hh(0.0, y)) - py * py, 0.0)
    return np.array([0.0, y, np.sqrt(ke), py])


def nodes(E):
    y0, y1 = y_range(E)
    pts = []
    for y in np.linspace(y0, y1, N_COL):
        pm = np.sqrt(max(2 * (E - phi_hh(0.0, y)), 0.0))
        for py in (np.linspace(-pm, pm, N_ROW) if pm > 1e-9 else [0.0]):
            pts.append((y, py))
    rng = np.random.default_rng(1)
    test = []
    while len(test) < N_TEST:
        y = rng.uniform(y0, y1)
        pm = np.sqrt(max(2 * (E - phi_hh(0.0, y)), 0.0))
        test.append((y, rng.uniform(-pm, pm)))
    return np.array(pts), np.array(test)


STRUCT = "--struct" in sys.argv
FIT = {round(r[0], 5): (r[1], r[2]) for r in np.loadtxt(ROOT / "results" / "toda_family_fit.txt")}


def work(args):
    E, y, py = args
    try:
        r = first_order(hh_z(E, y, py), scale=FIT[round(E, 5)] if STRUCT else None)
        return [*r["J"], *r["dJ"], *r["Om"], r["I"], r["ET"], r["h0"], r["mind"]]
    except Exception:
        return [np.nan] * 10


def main():
    nproc = [int(x) for x in sys.argv[1:] if x.isdigit()]
    tag = "toda_nodes_struct" if STRUCT else "toda_nodes"
    with Pool(nproc[0] if nproc else 10) as pool:
        for E in ENERGIES:
            P, Q = nodes(E)
            allp = np.vstack([P, Q])
            out = np.array(pool.map(work, [(E, y, p) for y, p in allp], chunksize=4))
            n = len(P)
            np.savez(ROOT / "results" / f"{tag}_E{E:.5f}.npz", y=P[:, 0], py=P[:, 1], v=out[:n],
                     ty=Q[:, 0], tpy=Q[:, 1], tv=out[n:],
                     cols="J1 J2 dJ1 dJ2 Om1 Om2 I E_T h0 min|k.Om|(k1!=0)")
            print(f"E={E:.4f}: {np.isfinite(out[:n, 0]).sum()}/{n} nodes ok", flush=True)


if __name__ == "__main__":
    main()

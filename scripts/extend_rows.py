"""Extra rows of exact member tori above the stored grid, for overlap_chaos_map.py.

That script places every pixel of HH's section on the member torus through it. Near y = 0 those tori have Toda energies
above the stored rows (structural_rows_k7.pkl), which were built around the averaged energy shell. These rows continue the
same grid (same spacing in E_T, the same 41 values of u, k1 <= 7 harmonics) up to the highest Toda energy of any pixel,
and are kept in their own file.
Writes results/structural_rows_k7_ext_E<E>.pkl.   Usage: .venv/Scripts/python scripts/extend_rows.py [E]   (default 0.105)
"""
import pickle
import sys
from multiprocessing import Pool
from pathlib import Path

if "--k7" not in sys.argv:
    sys.argv.append("--k7")                 # harmonics k1 <= 7, as in structural_rows_k7.pkl
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
import numpy as np  # noqa: E402
from structural_toda import row, params  # noqa: E402
from resonances import load_rows_file  # noqa: E402
from todahh.potentials import phi_hh, phi_toda  # noqa: E402

E = float(next((x for x in sys.argv[1:] if x[0].isdigit()), 0.105))


def needed_rows():
    """Toda energies continuing the stored rows' spacing up to the highest Toda energy of any pixel of the chaos map."""
    a, k, _ = params(E)
    cm = np.load(ROOT / "results" / f"chaosmap_hh_E{E:.5f}_n120_T3000.npz"); m = cm["mask"].astype(bool)
    Y, PY = cm["Y"][m], cm["PY"][m]
    px2 = 2 * (E - phi_hh(0, Y)) - PY ** 2; ok = px2 > 0
    top_pixel = (0.5 * (px2[ok] / k + PY[ok] ** 2 / k) + phi_toda(0 * Y[ok], a * Y[ok])).max()
    ets = sorted(o["E_T"] for o in load_rows_file("structural_rows.pkl") if abs(o["E"] - E) < 1e-4 and o["rows"])
    step = np.mean(np.diff(ets))
    n = int(np.ceil((top_pixel - ets[-1]) / step)) + 1
    return ets[-1] + step * np.arange(1, n + 1)


if __name__ == "__main__":
    new = needed_rows()
    print(f"E = {E}: building rows at E_T = {np.round(new, 5)}", flush=True)
    from overlap_chaos_map import low_priority
    with Pool(min(len(new), int(__import__("os").environ.get("NPROC", 6))), initializer=low_priority) as pool:
        out = pool.map(row, [(E, et) for et in new], chunksize=1)
    for o in out:
        print(f"E_T = {o['E_T']:.5f}: {'built' if o['rows'] else 'FAILED'}", flush=True)
    (ROOT / "results" / f"structural_rows_k7_ext_E{E:.4f}.pkl").write_bytes(pickle.dumps(out))

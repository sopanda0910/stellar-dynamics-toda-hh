"""Shared data for stickiness (scripts/stickiness.py), Poisson counts
(scripts/poisson_counts.py) and the orbit explorer.

For one energy E:
  1. chaos map, 120x120, T=3000 (cached in results/chaosmap_hh_*.npz)
  2. M long chaotic orbits (T = T_LONG), seeded deep inside the largest
     connected chaotic component, all section crossings recorded
     -> results/longorbits_hh_E<E>.npz  (orbit index, t, y, py per crossing)

Usage: python scripts/make_data.py E [M] [T_LONG]
Runtime (one core, from results/logs/make_data_*.log): ~5 min for the chaos map
(skipped if cached) + ~8 min for 16 orbits x T=1e5; ~2.4e5 crossings per energy.
Documented in docs/sections/stickiness.md.
"""
import sys
import time
from pathlib import Path

import numpy as np
from scipy import ndimage

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh.grid import chaos_map_cached          # noqa: E402
from todahh import fastint, start_on_x0, phi_hh   # noqa: E402

N_MAP, T_MAP = 120, 3000.0


def main_component(chaotic):
    """Boolean grid of the largest 8-connected chaotic component."""
    lab, nlab = ndimage.label(chaotic, structure=np.ones((3, 3)))
    if nlab == 0:
        return np.zeros_like(chaotic, dtype=bool)
    sizes = ndimage.sum(chaotic, lab, index=np.arange(1, nlab + 1))
    return lab == (1 + np.argmax(sizes))


def main(E, M=16, T_long=1e5):
    t0 = time.time()
    m = chaos_map_cached(E, "hh", n=N_MAP, t_end=T_MAP)
    print(f"E={E:.4f} map done ({time.time() - t0:.0f}s), "
          f"regular={m['regular_fraction']:.3f}", flush=True)

    chaotic = np.nan_to_num(m["chaotic"]) > 0.5
    comp = main_component(chaotic)
    # deep = component pixels whose 8 neighbours are all in the component
    deep = ndimage.binary_erosion(comp, structure=np.ones((3, 3)))
    if deep.sum() < M:
        deep = comp
    idx = np.argwhere(deep)
    rng = np.random.default_rng(int(E * 1e6))
    pick = idx[rng.choice(len(idx), size=min(M, len(idx)), replace=False)]
    w0 = np.array([start_on_x0(E, m["Y"][i, j], m["PY"][i, j], phi_hh) for i, j in pick])

    t1 = time.time()
    r = fastint.run(w0, T_long, pot="hh", dt=0.02, tangent=False, record_sos=True)
    oi, tt, yy, pyy = r["sos"]
    order = np.lexsort((tt, oi))
    out = ROOT / "results" / f"longorbits_hh_E{E:.5f}.npz"
    np.savez_compressed(out, E=E, T=T_long, i=oi[order], t=tt[order], y=yy[order],
                        py=pyy[order], w0=w0, component=comp, max_dE=r["dE"].max())
    print(f"E={E:.4f} long orbits done ({time.time() - t1:.0f}s): {len(oi)} crossings, "
          f"max dE={r['dE'].max():.1e} -> {out.name}", flush=True)


if __name__ == "__main__":
    E = float(sys.argv[1])
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 16
    T = float(sys.argv[3]) if len(sys.argv) > 3 else 1e5
    main(E, M, T)

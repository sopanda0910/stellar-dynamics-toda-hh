"""Follow HH's 1/8 chain periodic orbits (stable and unstable) in energy by natural continuation.

Why: the scan (torus_mapping_scan.py) seeds Newton from the mapped torus and accepts an orbit as "elliptic"
only if |trace| < 2. Above E = 0.11 that misses the 1/8 pair: the unstable orbit has a large trace and a small
Newton basin, and at E = 0.125 the island centre has period-doubled (trace < -2). Here both orbits are followed
from the known E = 0.105 pair (results/chain_barrier.txt) in steps dE = 0.000625, with linear extrapolation of the
seed. HH's barrier h = Delta S / (4 T_q) is then computed as in the scan (member units) and compared with the
mapped |h_K|. The result is written back into results/torus_mapping_scan.pkl (key 'h_hh', with 'h_hh_src').

Usage:  .venv/Scripts/python scripts/hh_chain_continuation.py          (~12 min; cached in results/*.pkl)
"""
import sys, pickle, pathlib, numpy as np
from multiprocessing import Pool
sys.path.insert(0, str(pathlib.Path(__file__).parent)); sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
import torus_mapping_scan as sc, torus_mapping as tm

ROOT = pathlib.Path(__file__).parents[1]
CACHE = ROOT / "results" / "hh_chain_continuation_1-8.pkl"
START = {"elliptic": (0.24311543, 0.18070757), "hyperbolic": (-0.03327554, 0.06038113)}   # HH units, E = 0.105


def follow(kind, dE=0.000625):
    z = np.array(START[kind]); zprev = None; out = {}
    for E in np.round(np.arange(0.105, 0.12501, dE), 6):
        guess = z if zprev is None else 2 * z - zprev
        sc.configure(E); a, k = tm.A_M, tm.KAP
        try:
            o = sc.hh_periodic([a * guess[0], guess[1] / np.sqrt(k)], 8)
        except Exception:
            break
        znew = np.array([o["z"][0] / a, o["z"][1] * np.sqrt(k)])
        if o["res"] > 1e-9 or np.hypot(*(znew - z)) > 0.03:     # lost the branch
            break
        zprev, z = z, znew
        out[E] = dict(z=z, tr=o["tr"], S=o["S"], T=o["T"])
    return kind, out


def main():
    if CACHE.exists():
        R = pickle.load(open(CACHE, "rb"))
    else:
        with Pool(2) as p:
            R = dict(p.map(follow, ["elliptic", "hyperbolic"]))
        pickle.dump(R, open(CACHE, "wb"))
    D = pickle.load(open(ROOT / "results" / "torus_mapping_scan.pkl", "rb"))
    lines = ["HH 1/8 chain periodic orbits followed in energy from E = 0.105 (member units of each energy's member)",
             "E       trace(stable)  trace(unstable)  h_HH = dS/(4T)   |h_K| mapped   ratio"]
    for E in sorted(R["elliptic"]):
        e, h = R["elliptic"].get(E), R["hyperbolic"].get(E)
        if not (e and h) or abs(E * 400 - round(E * 400)) > 1e-6:
            continue
        hh = abs(h["S"] - e["S"]) / (4 * 0.5 * (h["T"] + e["T"]))
        key = round(E, 3)
        hk = D[key]["1/8"]["hK"] if key in D else np.nan
        if key in D and not np.isfinite(D[key]["1/8"]["h_hh"]):
            D[key]["1/8"]["h_hh"] = hh; D[key]["1/8"]["h_hh_src"] = "continuation"
        lines.append(f"{E:.4f}  {e['tr']:+10.4f}  {h['tr']:+12.4f}     {hh:.4e}      {hk:.4e}    {hk / hh:.4f}")
    lines.append("Stable-orbit trace < -2 at E = 0.125: the island centre has period-doubled (inversion-unstable).")
    pickle.dump(D, open(ROOT / "results" / "torus_mapping_scan.pkl", "wb"))
    txt = "\n".join(lines)
    (ROOT / "results" / "hh_chain_continuation_1-8.txt").write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()

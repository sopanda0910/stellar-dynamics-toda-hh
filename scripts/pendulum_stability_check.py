"""Independent test of the pendulum built on the mapped tori: the stability of HH's own periodic orbits.

H = H'(J') + 2|h_K| cos(K.theta') is, near the resonance, a pendulum  (1/2) G p^2 + 2|h_K| cos(phi)  with small-libration
frequency nu = sqrt(2 G |h_K|). Over the period T_q of the chain's q-periodic orbits it predicts
    stable orbit:    trace = 2 cos(nu T_q),      unstable orbit:  trace = 2 cosh(nu T_q).
The torus mapping supplies |h_K|, the width W and the crossing frequency w; with Delta p = 2 sqrt(2|h_K|/G) and
W/2 = 2 pi q Delta p SC these give  nu T_q = 32 pi^2 q^2 |h_K| SC / (W w).  The traces of HH's numerically integrated
periodic orbits are not used anywhere in the mapping, so this tests the product G |h_K| (W tests the ratio).

HH's 1/8 pair comes from results/hh_chain_continuation_1-8.pkl; the 1/5 pair is continued here in the same way.
Writes results/pendulum_stability_check.txt.   Usage: .venv/Scripts/python scripts/pendulum_stability_check.py
"""
import pathlib, pickle, sys
from multiprocessing import Pool
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
import torus_mapping as tm            # noqa: E402
import torus_mapping_scan as sc       # noqa: E402

START = {"elliptic": (0.10317517, -0.05968014), "hyperbolic": (0.41678971, -0.07666907)}    # 1/5, E = 0.105, HH units
CACHE = ROOT / "results" / "hh_chain_continuation_1-5.pkl"


def follow(kind, dE=0.000625):
    z, zprev, out = np.array(START[kind]), None, {}
    for E in np.round(np.arange(0.105, 0.12501, dE), 6):
        g = z if zprev is None else 2 * z - zprev
        sc.configure(E); a, k = tm.A_M, tm.KAP
        o = sc.hh_periodic([a * g[0], g[1] / np.sqrt(k)], 5)
        zn = np.array([o["z"][0] / a, o["z"][1] * np.sqrt(k)])
        if o["res"] > 1e-9 or np.hypot(*(zn - z)) > 0.03:
            print(kind, E, "lost"); break
        zprev, z = z, zn
        out[E] = dict(z=z, tr=o["tr"], S=o["S"], T=o["T"])
    return kind, out


def main():
    if CACHE.exists():
        R5 = pickle.loads(CACHE.read_bytes())
    else:
        with Pool(2) as p:
            R5 = dict(p.map(follow, ["elliptic", "hyperbolic"]))
        CACHE.write_bytes(pickle.dumps(R5))
    R8 = pickle.loads((ROOT / "results" / "hh_chain_continuation_1-8.pkl").read_bytes())
    D = pickle.loads((ROOT / "results" / "torus_mapping_scan.pkl").read_bytes())
    L = ["nu T_q: pendulum on the mapped torus vs HH's periodic orbits (stable: arccos(tr/2), unwrapped; unstable: arccosh(tr/2))",
         "E       chain  pendulum   HH stable   HH unstable   HH mean   pendulum/mean   trace stable  trace unstable"
         "   |h_K| mapped/HH barrier"]
    for name, R, q in (("1/5", R5, 5), ("1/8", R8, 8)):
        Es = sorted(R["elliptic"]); ph = []
        for E in Es:                                  # unwrap the rotation angle: it grows with E through pi, 2 pi
            c = np.clip(R["elliptic"][E]["tr"] / 2, -1, 1); b = np.arccos(c)
            cand = [b, 2 * np.pi - b, 2 * np.pi + b]
            t = b if len(ph) == 0 else (2 * ph[-1] - ph[-2] if len(ph) > 1 else ph[-1])
            ph.append(min(cand, key=lambda x: abs(x - t)))
        for E, pe in zip(Es, ph):
            if round(E, 4) not in D or abs(E - round(E, 3)) > 1e-9 or E not in R["hyperbolic"]:
                continue
            sc.configure(E); r = D[round(E, 4)][name]
            x = 32 * np.pi ** 2 * q ** 2 * r["hK"] * tm.SC / (r["W"] * r["w"])
            e, h = R["elliptic"][E], R["hyperbolic"][E]
            lam = np.arccosh(h["tr"] / 2); m = (pe + lam) / 2
            ok = abs(e["tr"]) < 2
            hb = abs(h["S"] - e["S"]) / (2 * (h["T"] + e["T"]))
            L.append(f"{E:.4f}  {name}   {x:8.4f}   {(f'{pe:8.4f}' if ok else '  unst. ')}    {lam:8.4f}     "
                     f"{(f'{m:8.4f}' if ok else '    -   ')}   {(f'{x / m:8.4f}' if ok else '    -   ')}        "
                     f"{e['tr']:+9.4f}     {h['tr']:+9.4f}        {r['hK'] / hb:.4f}")
    (ROOT / "results" / "pendulum_stability_check.txt").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()

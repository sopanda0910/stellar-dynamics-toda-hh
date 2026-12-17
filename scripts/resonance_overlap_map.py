"""Torus mapping of three neighbouring loop-side chains, 1/5, 2/13 and 1/8, keeping the fitted maps so that their island
separatrices can be drawn on the section (scripts/resonance_overlap_figs.py).

Why 2/13: at the breakup energy s(1/5, 1/8) ~ 0.69 < 1, so the 1/5 and 1/8 islands themselves do not touch. The 2/13 chain
lies between them (K = (2, -11): rho = 2/13 ~ 0.154), and it is wide enough by E ~ 0.125 to reach both. Overlap therefore has
to be drawn with it.

For each HH energy E and chain, as in torus_mapping_scan.py (point transformation, n1 <= 8):
  toy grid of exact member tori; point transformation fitted on the chain; 15 fitted tori on a grid of J' around it;
  H'(J') (quadratic); the resonant torus J'_res (H' = E'', K.Omega' = 0); its fitted map; the complex h_K in the new angles
  (so its phase too); the twist G = K.H''.K; the full width W.
All fitted map parameters are kept (results/resonance_overlap_E<E>.pkl). HH check for 2/13 at E = 0.105: |h_K| against HH's
barrier Delta S / (4 T_q) from results/chain_barrier.txt.

Usage: .venv/Scripts/python scripts/resonance_overlap_map.py [E ...]     (default 0.105 0.115 0.125; ~20-30 min per energy)
"""
import pickle
import re
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
import torus_mapping as tm  # noqa: E402
import torus_mapping_scan as sc  # noqa: E402
import point_transform as ptm  # noqa: E402

N1 = 8                                                     # Fourier vectors n1 <= 8 (with the point transformation)
# chain: K, number of islands q = K1 - K2, rough full widths (HH area) at E = 0.105 and 0.125 (only to size the toy grid)
CHAINS = {"1/5": dict(K=(1, -4), q=5, W105=0.0332, W125=0.096),
          "2/13": dict(K=(2, -11), q=13, W105=0.005, W125=0.029),
          "1/8": dict(K=(1, -7), q=8, W105=0.0297, W125=0.071)}


def ranges(E, c):
    """(half-range of J1' - J2' fitted, extra J1 - J2 reached by the maps, half-range in J1) for chain c at energy E."""
    W = c["W105"] * (c["W125"] / c["W105"]) ** ((E - 0.105) / 0.02)
    dBfit = max(0.003, 0.6 * W / (2 * np.pi * tm.SC))       # 0.6 x the full width: the fits bracket the whole island
    swing = 0.0075 * (E / 0.105) ** 2 + 0.002
    dA = 0.0105 * (E / 0.105) ** 2 + 0.005
    return dBfit, swing, dA


def map_chain(E, name):
    c = CHAINS[name]; K = np.array(c["K"])
    sc.configure(E)
    H0, G0 = tm.H_t, tm.gradH_t
    J1c, Bc = sc.chain_guess(E, K)
    dBfit, swing, dA = ranges(E, c)
    f = ROOT / "results" / f"torus_mapping_toy_{name.replace('/', '-')}_E{E:.4f}.npz"
    if name == "2/13":
        f = ROOT / "results" / f"resonance_overlap_toy_2-13_E{E:.4f}.npz"
    if not f.exists():                                     # toy grid, as in torus_mapping_scan.run_energy
        Bmin = max(Bc - dBfit - swing, 0.002)
        A = np.arange(J1c - dA, J1c + dA + 1e-9, 0.002)
        S = np.arange(np.sqrt(Bmin), np.sqrt(Bc + dBfit + swing) + 0.0074, 0.0074)
        with Pool(14) as pool:
            outn = pool.map(sc._toy_node, [(E, a, s) for a in A for s in S], chunksize=1)
        np.savez(f, A=A, S=S, Z=np.array([o[0] for o in outn]).reshape(len(A), len(S), 4, tm.NG, tm.NG))
    d = np.load(f); toy = tm.Toy(d["A"], d["S"], d["Z"])
    c_pt = ptm.fit_transformation(toy, (J1c, J1c - Bc), K, N1)
    tm.H_t, tm.gradH_t = ptm.pt_hamiltonian(c_pt, H0)
    # 15 tori around the chain
    As = J1c + np.array([-0.003, 0.0, 0.003]); Bs = Bc + np.linspace(-dBfit, dBfit, 5)
    keys = [(A, B) for A in As for B in Bs]
    with Pool(6, initializer=sc._init, initargs=(E, str(f), c_pt)) as pool:
        fl = pool.map(sc._fit, [((A, A - B), K, N1) for (A, B) in keys], chunksize=1)
    fits = dict(zip(keys, fl))
    Hf, gf, Hess = tm.Hq_model(fits)

    def J_on_shell(B):
        A = brentq(lambda A: Hf(np.array([A, A - B])) - tm.E2, As[0] - 0.03, As[-1] + 0.03)
        return np.array([A, A - B])

    def rho(B):
        Om = gf(J_on_shell(B))
        return Om[1] / Om.sum()
    Bres = brentq(lambda B: K @ gf(J_on_shell(B)), Bs[0], Bs[-1])
    Jres = J_on_shell(Bres)
    N = tm.mode_set(K, N1, 24)
    fr = tm.fit_torus(toy, Jres, N)
    d1, d2, _ = tm.param_derivs(fits, Jres)
    coeff, *_ = tm.new_angle_coeffs(toy, Jres, N, fr["p"], d1, d2)
    hK = coeff(K)                                          # complex: |h_K| and its phase
    drho = (rho(Bres + 1e-5) - rho(Bres - 1e-5)) / 2e-5 / (2 * np.pi)
    W = 8 * np.sqrt(np.pi * abs(hK) / (gf(Jres).sum() * abs(drho))) * tm.SC
    G = float(K @ Hess @ K)
    tm.H_t, tm.gradH_t = H0, G0
    out = dict(E=E, name=name, K=K, q=c["q"], keys=keys, P=np.array([fits[k]["p"] for k in keys]), Jres=Jres,
               p_res=fr["p"], hK=hK, G=G, W=W, A_c=2 * np.pi * Bres * tm.SC, drho=drho / tm.SC, c_pt=c_pt, N1=N1,
               rms=fr["rms"] / tm.E2, toy_file=str(f), A_M=tm.A_M, KAP=tm.KAP)
    print(f"E={E:.4f} {name}: A_c {out['A_c']:.4f}  |h_K| {abs(hK):.4e}  phase {np.angle(hK):+.3f}  G {G:+.1f}  "
          f"W {W:.4f}  rms/E {out['rms']:.1e}", flush=True)
    return out


def hh_barrier_2_13():
    """HH's own |h_K| for the 2/13 chain at E = 0.105 (member units), from chain_barrier.txt."""
    sc.configure(0.105)
    blk = (ROOT / "results" / "chain_barrier.txt").read_text().split("== E=0.105 chain 2/13 side 0")[1].split("==")[0]
    Ts = [float(x) for x in re.findall(r"T ([0-9.]+)", blk)][:2]
    dS = abs(float(re.search(r"DeltaS \(hyp - ell\) = ([-+0-9.e]+)", blk).group(1)))
    return dS / (4 * np.mean(Ts) * tm.KAP)


def main():
    Es = [float(x) for x in sys.argv[1:] if x[0].isdigit()] or [0.105, 0.115, 0.125]
    for E in Es:
        res = {name: map_chain(E, name) for name in CHAINS}
        (ROOT / "results" / f"resonance_overlap_E{E:.4f}.pkl").write_bytes(pickle.dumps(res))
        a, b, c = res["1/5"], res["2/13"], res["1/8"]
        s1 = (a["W"] + b["W"]) / 2 / abs(b["A_c"] - a["A_c"])
        s2 = (b["W"] + c["W"]) / 2 / abs(c["A_c"] - b["A_c"])
        s0 = (a["W"] + c["W"]) / 2 / abs(c["A_c"] - a["A_c"])
        print(f"E={E:.4f}: s(1/5, 2/13) = {s1:.3f}   s(2/13, 1/8) = {s2:.3f}   [s(1/5, 1/8) = {s0:.3f}]", flush=True)
        if abs(E - 0.105) < 1e-9:
            hh = hh_barrier_2_13()
            print(f"   2/13 check: mapped |h_K| {abs(b['hK']):.4e}, HH barrier {hh:.4e}, ratio {abs(b['hK']) / hh:.4f}", flush=True)


if __name__ == "__main__":
    main()

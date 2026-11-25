"""Idea 1: second-order resonant theory for the triple-orbit island.

Lie transform of H = H0(J) + H1(J, theta), H1 = sum h_k e^{ik.theta}, keeping the
resonant harmonics K = (0, 3m) (resonant on the torus u = 0) and removing the
rest with w = sum_{k nonres} h_k e^{ik.theta} / (i k.Omega). At second order
the new Hamiltonian contains <{H1_nr, w}>/2 (the average H2, scripts/
second_order.py) plus a correction to every resonant harmonic. For K = (0, 3):
    C_K = 1/2 sum_{k + k' = K} [ (k . dW_k'/dJ) h_k - (k' . dh_k/dJ) W_k' ],
    W_k = h_k / (k.Omega),   k, k' non-resonant (k_1 != 0).
The pendulum about the triple orbit then has strength |h_K + C_K| and the
second-order twist G of H_T + h_0 + H2. The angle origin (the torus point on
x = 0, p_y = 0) lies on a Lagrangian surface, so the angles are canonical and
J-derivatives of the complex h_k are meaningful.

Applied to plain Toda and to the structurally fitted member; compared with HH
and the oscillator normal form (stable / unstable triple residues, island width).

Writes results/second_order_resonant.txt
"""
import pickle
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import RectBivariateSpline

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from resonances import ENERGIES, U, K1_MAX, K2_MAX  # noqa: E402
from second_order import Grid2, rows_of  # noqa: E402

FIT = {round(r[0], 5): r for r in np.loadtxt(ROOT / "results" / "toda_family_fit.txt")}
K = (0, 3)


def correction(rows, E2, order_ET=1, K=(0, 3)):
    g = Grid2(rows, keep_k1_zero=False, u_min=-0.97)
    ET = g.ET_on(E2, 0.0, order_ET)
    H = np.array([[t["h"] for t in r["rows"]] for r in rows])          # (nE, nu, k1, k2)
    Om = np.array([[t["Om"] for t in r["rows"]] for r in rows])        # (nE, nu, 2)
    Bm = g.B(ET, 0.0)
    Im = g.imax(ET)

    def vg(F):
        """value and d/dJ at (ET, u = 0) of a complex field on the nodes."""
        out = []
        for part in (F.real, F.imag):
            sp = RectBivariateSpline(g.ET, U, part, kx=3, ky=3)
            v = sp.ev(ET, 0.0)
            grad = np.array([sp.ev(ET, 0.0, dx=1), sp.ev(ET, 0.0, dy=1) / Im]) @ Bm   # u = 0: no dImax term
            out.append((v, grad))
        return out[0][0] + 1j * out[1][0], out[0][1] + 1j * out[1][1]

    def idx(k):
        return k[0] + K1_MAX, k[1] + K2_MAX

    C = 0.0 + 0.0j
    n_pairs = 0
    for k1 in range(-K1_MAX, K1_MAX + 1):
        if k1 == 0:
            continue
        for k2 in range(-K2_MAX, K2_MAX + 1):
            kp = (-k1, K[1] - k2)
            if abs(kp[1]) > K2_MAX:
                continue
            k = (k1, k2)
            dk = k1 * Om[..., 0] + k2 * Om[..., 1]
            dkp = kp[0] * Om[..., 0] + kp[1] * Om[..., 1]
            if np.abs(dk).min() < 0.02 * Om[..., 0].min() or np.abs(dkp).min() < 0.02 * Om[..., 0].min():
                continue                      # near-resonant: belongs to the resonant normal form
            hk, ghk = vg(H[(slice(None), slice(None)) + idx(k)])
            Wkp, gWkp = vg(H[(slice(None), slice(None)) + idx(kp)] / dkp)
            C += 0.5 * ((np.array(k) @ gWkp) * hk - (np.array(kp) @ ghk) * Wkp)
            n_pairs += 1
    hK, _ = vg(H[(slice(None), slice(None)) + idx(K)])
    # twist: first order (H_T + h0) and second order (+ H2)
    Kv = np.array(K)
    G1 = Kv @ g.hessian_order(g.ET_on(E2, 0.0, 1), 0.0, 1) @ Kv
    G2 = Kv @ g.hessian_order(g.ET_on(E2, 0.0, 2), 0.0, 2) @ Kv
    Om1 = g.freqs(g.ET_on(E2, 0.0, 2), 0.0, 2)[0]
    return dict(hK=hK, C=C, G1=G1, G2=G2, Om1=Om1, n=n_pairs)


def predictions(c):
    out = {}
    for lab, G, h in (("1st", c["G1"], abs(c["hK"])), ("2nd", c["G2"], abs(c["hK"] + c["C"]))):
        rho = np.sqrt(2 * abs(G) * h) / c["Om1"]
        out[lab] = (np.sin(np.pi * rho) ** 2, -np.sinh(np.pi * rho) ** 2, np.sqrt(h / abs(G)))
    return out


def main():
    fam = np.loadtxt(ROOT / "results" / "periodic_families_hh.txt")
    f = lambda k, c, E: float(np.interp(E, fam[fam[:, 0] == k][:, 1], fam[fam[:, 0] == k][:, c]))
    S = np.loadtxt(ROOT / "results" / "stability_compare.txt")
    s10 = S[S[:, 0] == 10]
    refs = {"Toda": (pickle.loads((ROOT / "results" / "resonance_rows.pkl").read_bytes()), False),
            "structural": (pickle.loads((ROOT / "results" / "structural_rows.pkl").read_bytes()), True)}
    rows = []
    for E in ENERGIES:
        Rs_hh, Ru_hh = f(2, 5, E), f(1, 5, E)
        line = [E, Rs_hh, Ru_hh, np.interp(E, s10[:, 1], s10[:, 6]), np.interp(E, s10[:, 1], s10[:, 4])]
        msg = [f"E={E:.4f}: HH R_s={Rs_hh:.4f} R_u={Ru_hh:.4f} | N=10 R_s={line[3]:.4f} R_u={line[4]:.4f}"]
        for name, (out, struct) in refs.items():
            if struct:
                rs = sorted([o for o in out if abs(o["E"] - E) < 1e-9 and o["rows"] is not None], key=lambda r: r["E_T"])
                E2 = E / FIT[round(E, 5)][2]
            else:
                rs, E2 = rows_of(E, out), E
            c = correction(rs, E2)
            p = predictions(c)
            msg.append(f"   {name:10s}: |h03|={abs(c['hK']):.3e} C={abs(c['C']):.3e} (phase rel {np.angle(c['C'] / c['hK'], deg=True):+.0f} deg, "
                       f"{c['n']} pairs) |h+C|/|h|={abs(c['hK'] + c['C']) / abs(c['hK']):.3f} G {c['G1']:.1f}->{c['G2']:.1f} | "
                       f"R_s 1st {p['1st'][0]:.4f} 2nd {p['2nd'][0]:.4f} | R_u 1st {p['1st'][1]:.4f} 2nd {p['2nd'][1]:.4f} | "
                       f"width x{p['2nd'][2] / p['1st'][2]:.3f}")
            line += [abs(c["C"]) / abs(c["hK"]), abs(c["hK"] + c["C"]) / abs(c["hK"]), c["G2"] / c["G1"],
                     p["1st"][0], p["2nd"][0], p["1st"][1], p["2nd"][1], p["2nd"][2] / p["1st"][2]]
        print("\n".join(msg), flush=True)
        rows.append(line)
    np.savetxt(ROOT / "results" / "second_order_resonant.txt", np.array(rows), fmt="%.6g",
               header="E Rs_HH Ru_HH Rs_N10 Ru_N10 " + " ".join(
                   f"{q}_{n}" for n in ("toda", "struct") for q in
                   ("C_over_h", "hratio", "Gratio", "Rs1", "Rs2", "Ru1", "Ru2", "width_ratio")))


if __name__ == "__main__":
    main()

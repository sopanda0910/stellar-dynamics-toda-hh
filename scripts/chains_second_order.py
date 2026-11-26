"""All loop-side resonance chains at second order, including the third-harmonic
chains 1/4 = (3,-9) and 1/3 = (3,-6), and the loop-island survival prediction.

Chains K = (k1, k2), k1 = 1..3, primitive, allowed by the 3-fold selection rule
k2 - 2 k1 = 0 (mod 3), at rotation number rho_K = k1 / (k1 - k2) < rho_loop:
location from the second-order frequencies (H_T + h0 + H2), twist G from them,
amplitude |h_K| (first order) and |h_K + C_K| (second order, C_K as in
scripts/second_order_full.py). Half-width in rotation number
w = 2 sqrt(2 G |h|) |d rho / d(K.Omega)|. The triple island (0,3) at rho = 0 with
its second-order width.

Loop-island survival: the resonance cluster attached to the triple island
(zones added while they touch the cluster or overlap the last added zone with
s >= s_c) and the section area of tori beyond it, f = 1 - 2 (J1 - J2)/J1(0)
(scripts/chaotic_fraction.py), compared with HH's measured loop islands.

Writes results/chains_second_order.txt
"""
import pickle
import sys
from math import gcd
from pathlib import Path

import numpy as np
from scipy.interpolate import RectBivariateSpline

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from resonances import U, K1_MAX, K2_MAX  # noqa: E402
from second_order import Grid2, rho_loop  # noqa: E402
from second_order_full import C_field  # noqa: E402
from chirikov_dense import ENERGIES_D, OLD, fit_member  # noqa: E402

ENERGIES_C = [e for e in ENERGIES_D if e < 0.149]   # at 0.15 second order breaks down (triple half-width > 1)

HH_LOOP = {0.115: 0.550, 0.125: 0.320, 0.135: 0.270, 0.145: 0.181}   # results of scripts/chaotic_fraction.py


def chains(rows, E2):
    gl = Grid2(rows)                                    # loop side, k1 = 0 terms kept in H2
    gf = Grid2(rows, keep_k1_zero=False, u_min=-0.97)   # whole family (triple island, total area)
    us = np.linspace(0.32, 0.96, 260)
    ET = np.array([gl.ET_on(E2, u, 2) for u in us])
    Om = np.array([gl.freqs(e, u, 2) for e, u in zip(ET, us)])
    rho = Om[:, 1] / Om.sum(1)
    rl = rho_loop(gl, E2, 2)
    sel = U >= 0.3 - 1e-9
    zones = []
    for k1 in (1, 2, 3):
        for k2 in range(-K2_MAX, 0):
            if (k2 - 2 * k1) % 3:
                continue                                   # symmetry-forbidden
            g_ = gcd(k1, -k2)
            if g_ > 1 and ((k2 // g_) - 2 * (k1 // g_)) % 3 == 0:
                continue                                   # a multiple of an allowed lower harmonic
            # (kept: primitive allowed vectors, and the lowest allowed multiple of a forbidden
            #  primitive vector, e.g. (3,-9) for rho = 1/4 and (3,-6) for rho = 1/3)
            K = np.array([k1, k2])
            rK = k1 / (k1 - k2)
            if not (rho.min() < rK < min(rl, rho.max())):
                continue
            s = Om @ K
            z = np.nonzero(np.sign(s[:-1]) != np.sign(s[1:]))[0]
            if not len(z):
                continue
            i = z[-1]; f = s[i] / (s[i] - s[i + 1])
            u_r = us[i] + f * (us[i + 1] - us[i]); ET_r = ET[i] + f * (ET[i + 1] - ET[i])
            G = K @ gl.hessian_order(ET_r, u_r, 2) @ K
            H = np.array([[t["h"][k1 + K1_MAX, k2 + K2_MAX] for t in r["rows"]] for r in rows])[:, sel]
            h1 = RectBivariateSpline(gl.ET, U[sel], H.real).ev(ET_r, u_r) + 1j * RectBivariateSpline(gl.ET, U[sel], H.imag).ev(ET_r, u_r)
            C = C_field(rows, gl, (k1, k2), [(ET_r, u_r)], 0.3)[0]
            d = abs(np.gradient(rho, us)[i] / np.gradient(s, us)[i])
            zones.append(dict(K=(k1, k2), rho=rK, u=u_r, w1=2 * np.sqrt(2 * abs(G) * abs(h1)) * d,
                              w2=2 * np.sqrt(2 * abs(G) * abs(h1 + C)) * d, h1=abs(h1), h2=abs(h1 + C)))
    # triple island, second order
    ET0 = gf.ET_on(E2, 0.0, 2)
    G03 = np.array([0, 3]) @ gf.hessian_order(ET0, 0.0, 2) @ np.array([0, 3])
    H03 = np.array([[t["h"][K1_MAX, K2_MAX + 3] for t in r["rows"]] for r in rows])
    h03 = complex(RectBivariateSpline(gf.ET, U, H03.real).ev(ET0, 0.0), RectBivariateSpline(gf.ET, U, H03.imag).ev(ET0, 0.0))
    C03 = C_field(rows, gf, (0, 3), [(ET0, 0.0)], -0.97)[0]
    w03 = 2 * np.sqrt(2 * abs(G03) * abs(h03 + C03)) / (3 * gf.freqs(ET0, 0.0, 2).sum())
    # area map along the energy surface
    J1 = np.array([gl.v("J1", e, u) for e, u in zip(ET, us)]); J2 = np.array([gl.v("J2", e, u) for e, u in zip(ET, us)])
    J10 = gf.v("J1", ET0, 0.0)
    farea = 1 - 2 * (J1 - J2) / J10
    return zones, w03, rho, farea, rl


def surviving(zones, w03, rho, farea, rl, s_c, key):
    z = sorted(zones, key=lambda q: q["rho"])
    edge, lr, lw = w03, 0.0, w03
    for q in z:
        r, w = q["rho"], q[key]
        if r - w <= edge or (w + lw) / (r - lr) >= s_c:
            edge = max(edge, min(r + w, rl)); lr, lw = r, w
        else:
            break
    o = np.argsort(rho)
    return 1 - float(np.interp(edge, rho[o], farea[o])), edge


def main():
    struct_old = pickle.loads((ROOT / "results" / "structural_rows.pkl").read_bytes())
    dense = pickle.loads((ROOT / "results" / "dense_rows.pkl").read_bytes())
    table = []
    for E in ENERGIES_C:
        k = round(E, 5)
        a, kap = (OLD[k][1], OLD[k][2]) if k in OLD else tuple(fit_member(E)[:2])
        rs = ([o for o in struct_old if abs(o["E"] - k) < 1e-4 and o["rows"] is not None] if k in OLD else
              [o for o in dense if o["key"][0] == k and o["rows"] is not None])
        rs = sorted(rs, key=lambda r: r["E_T"])
        try:
            zones, w03, rho, farea, rl = chains(rs, k / kap)
        except ValueError as e:
            print(f"E={E:.4f}: skipped ({e})"); continue
        desc = ", ".join(f"{q['K']} rho={q['rho']:.3f} w {q['w1']:.1e}->{q['w2']:.1e}" for q in zones
                         if max(q["w1"], q["w2"]) > 1e-4)
        L = {(s, key): surviving(zones, w03, rho, farea, rl, s, key) for s in (1.0, 2 / 3) for key in ("w1", "w2")}
        hh = HH_LOOP.get(k, np.nan)
        get = lambda K, f: next((q[f] for q in zones if q["K"] == K), np.nan)
        table.append((E, rl, w03, get((3, -9), "w1"), get((3, -9), "w2"), get((3, -6), "w1"), get((3, -6), "w2"),
                      L[(1.0, "w1")][0], L[(1.0, "w2")][0], L[(2 / 3, "w2")][0], hh))
        print(f"E={E:.4f}: rho_loop={rl:.3f} w03={w03:.3f} | {desc}\n"
              f"   loop-island area: 1st-order chains {L[(1.0, 'w1')][0]:.3f} | 2nd-order chains {L[(1.0, 'w2')][0]:.3f} "
              f"(s_c=1), {L[(2 / 3, 'w2')][0]:.3f} (s_c=2/3) | HH {hh:.3f}", flush=True)
    np.savetxt(ROOT / "results" / "chains_second_order.txt", np.array(table), fmt="%.6g",
               header="E rho_loop2 w03_2 w_3m9_1 w_3m9_2 w_3m6_1 w_3m6_2 loop_area_w1_sc1 loop_area_w2_sc1 "
                      "loop_area_w2_sc23 HH_loop_area")


if __name__ == "__main__":
    main()

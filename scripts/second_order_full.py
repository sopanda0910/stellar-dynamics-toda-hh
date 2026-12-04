"""Complete second-order theory about the structural Toda member.

Upgrades over scripts/second_order_resonant.py / asymmetric_resonance.py:
 (a) the second-order resonant correction C_(0,3)(J) is computed on the whole
     torus grid (not only at u = 0) and the full one-resonance Hamiltonian uses
     |h_(0,3) + C_(0,3)|(J);
 (b) the 1/5 loop chain K = (1,-4) at second order: located with the
     second-order frequencies (H_T + h0 + H2), twist G from them, amplitude
     |h_K + C_K|;
 (c) the second-order Chirikov overlap of the triple island and the 1/5 chain,
     on the dense energy grid (1/12 ... 0.15), against HH's measured chaos.

    C_K = 1/2 sum_{k + k' = K} [ (k . dW_k'/dJ) h_k - (k' . dh_k/dJ) W_k' ],  W = h / (k.Omega),
over non-resonant k, k' (|k.Omega| > 0.02 Omega_1 everywhere on the region used:
the whole family for K = (0,3), the loop side u >= 0.3 for the chain).
Selection rule of the 3-fold symmetry: h_k = 0 unless k2 - 2 k1 = 0 mod 3; it is
linear, so it holds at every order (the 1/4 chain can only come from (3,-9)).

Writes results/second_order_full.txt, figures/06_structural_member/second_order_full.png
"""
import pickle
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import RectBivariateSpline

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from resonances import U, K1_MAX, K2_MAX, load_rows_file, SUF7# noqa: E402
from second_order import Grid2, rho_loop  # noqa: E402
from asymmetric_resonance import Resonant  # noqa: E402
from chirikov_dense import ENERGIES_D, OLD, fit_member  # noqa: E402
from todahh import plotstyle as ps  # noqa: E402


def C_field(rows, g, K, pts, u_min):
    """Second-order correction C_K at points pts = [(ET, u), ...]."""
    sel = U >= u_min - 1e-9
    Us = U[sel]
    H = np.array([[t["h"] for t in r["rows"]] for r in rows])[:, sel]
    Om = np.array([[t["Om"] for t in r["rows"]] for r in rows])[:, sel]
    ET = np.array([p[0] for p in pts]); uu = np.array([p[1] for p in pts])
    Im, dIm = g.imax(ET), g.imax(ET, 1)
    Bs = [g.B(e, u) for e, u in pts]

    def vg(F):
        val = np.zeros(len(pts), complex); grad = np.zeros((len(pts), 2), complex)
        for part, fac in ((F.real, 1.0), (F.imag, 1j)):
            sp = RectBivariateSpline(g.ET, Us, part, kx=3, ky=3)
            v = sp.ev(ET, uu); fE = sp.ev(ET, uu, dx=1); fu = sp.ev(ET, uu, dy=1)
            dE_I = fE - fu * uu * dIm / Im
            dI_E = fu / Im
            val += fac * v
            grad += fac * np.array([np.array([a, b]) @ B for a, b, B in zip(dE_I, dI_E, Bs)])
        return val, grad

    o1 = Om[..., 0].min()
    C = np.zeros(len(pts), complex)
    for k1 in range(-K1_MAX, K1_MAX + 1):
        for k2 in range(-K2_MAX, K2_MAX + 1):
            kp = (K[0] - k1, K[1] - k2)
            if abs(kp[0]) > K1_MAX or abs(kp[1]) > K2_MAX or (k1, k2) == (0, 0) or kp == (0, 0):
                continue
            if (k2 - 2 * k1) % 3 or (kp[1] - 2 * kp[0]) % 3:
                continue                                   # symmetry-forbidden: h = 0
            dk = k1 * Om[..., 0] + k2 * Om[..., 1]
            dkp = kp[0] * Om[..., 0] + kp[1] * Om[..., 1]
            if np.abs(dk).min() < 0.02 * o1 or np.abs(dkp).min() < 0.02 * o1:
                continue                                   # resonant on this region
            hk, ghk = vg(H[..., k1 + K1_MAX, k2 + K2_MAX])
            Wkp, gWkp = vg(H[..., kp[0] + K1_MAX, kp[1] + K2_MAX] / dkp)
            C += 0.5 * ((gWkp @ np.array([k1, k2])) * hk - (ghk @ np.array(kp)) * Wkp)
    return C


class ResonantC(Resonant):
    """Full one-resonance Hamiltonian with |h_(0,3) + C_(0,3)|(J) on the grid."""

    def __init__(self, rows, order, Agrid):
        super().__init__(rows, order)
        self.sA = RectBivariateSpline(self.g.ET, U, Agrid, kx=3, ky=3)


def triple(rows, E2, scale_T):
    g = Grid2(rows, keep_k1_zero=False, u_min=-0.97)
    pts = [(e, u) for e in g.ET for u in U]
    C = C_field(rows, g, (0, 3), pts, -0.97).reshape(len(g.ET), len(U))
    H03 = np.array([[t["h"][K1_MAX, K2_MAX + 3] for t in r["rows"]] for r in rows])
    out = {}
    for lab, A in (("1st", np.abs(H03)), ("2nd", np.abs(H03 + C))):
        res = ResonantC(rows, 1 if lab == "1st" else 2, A)
        for c in (-1.0, 1.0):
            o = res.orbit(E2, c)
            rho = np.sqrt(abs(o["nu2"])) / o["Om1"]
            kind = "s" if o["nu2"] > 0 else "u"
            out[f"R{kind}_{lab}"] = np.sin(np.pi * rho) ** 2 if kind == "s" else -np.sinh(np.pi * rho) ** 2
            out[f"T{kind}_{lab}"] = 2 * np.pi / o["Om1"] / scale_T
    # zone half-width in rotation number at u = 0 (second order): w = 2 sqrt(2 G |h|) |d rho/ds|, s = 3 Omega_2
    for lab, order, A in (("1st", 1, np.abs(H03)), ("2nd", 2, np.abs(H03 + C))):
        ET0 = g.ET_on(E2, 0.0, order)
        G = np.array([0, 3]) @ g.hessian_order(ET0, 0.0, order) @ np.array([0, 3])
        h = float(RectBivariateSpline(g.ET, U, A).ev(ET0, 0.0))
        Om = g.freqs(ET0, 0.0, order)
        out[f"w03_{lab}"] = 2 * np.sqrt(2 * abs(G) * h) / (3 * Om.sum())
    return out


def chain(rows, E2, K=(1, -4)):
    gl = Grid2(rows)                                  # loop side u >= 0.3, k1 = 0 terms kept
    us = np.linspace(0.35, 0.96, 245)
    out = {}
    for lab, order in (("1st", 1), ("2nd", 2)):
        ET = np.array([gl.ET_on(E2, u, order) for u in us])
        Om = np.array([gl.freqs(e, u, order) for e, u in zip(ET, us)])
        s = Om @ np.array(K)
        z = np.nonzero(np.sign(s[:-1]) != np.sign(s[1:]))[0]
        if not len(z):
            out[f"w15_{lab}"] = np.nan; out[f"u15_{lab}"] = np.nan; continue
        i = z[-1]
        f = s[i] / (s[i] - s[i + 1])
        u_r = us[i] + f * (us[i + 1] - us[i]); ET_r = ET[i] + f * (ET[i + 1] - ET[i])
        G = np.array(K) @ gl.hessian_order(ET_r, u_r, order) @ np.array(K)
        hK = gl.hk(ET_r, u_r, K)
        if lab == "2nd":
            hc = np.array([[t["h"][K[0] + K1_MAX, K[1] + K2_MAX] for t in r["rows"]] for r in rows])[:, U >= 0.3 - 1e-9]
            h0c = RectBivariateSpline(gl.ET, U[U >= 0.3 - 1e-9], hc.real).ev(ET_r, u_r) + \
                1j * RectBivariateSpline(gl.ET, U[U >= 0.3 - 1e-9], hc.imag).ev(ET_r, u_r)
            hK = abs(h0c + C_field(rows, gl, K, [(ET_r, u_r)], 0.3)[0])
        rho = Om[:, 1] / Om.sum(1)
        d = np.gradient(rho, us)[i] / np.gradient(s, us)[i]
        out[f"w15_{lab}"] = 2 * np.sqrt(2 * abs(G) * hK) * abs(d)
        out[f"u15_{lab}"] = u_r
    return out


def main():
    struct_old = load_rows_file("structural_rows.pkl")
    dense = load_rows_file("dense_rows.pkl")
    fam = np.loadtxt(ROOT / "results" / "periodic_families_hh.txt")
    f = lambda kk, c, E: float(np.interp(E, fam[fam[:, 0] == kk][:, 1], fam[fam[:, 0] == kk][:, c]))
    table = []
    for E in ENERGIES_D:
        k = round(E, 5)
        a, kap = (OLD[k][1], OLD[k][2]) if k in OLD else tuple(fit_member(E)[:2])
        rs = ([o for o in struct_old if abs(o["E"] - k) < 1e-4 and o["rows"] is not None] if k in OLD else
              [o for o in dense if o["key"][0] == k and o["rows"] is not None])
        rs = sorted(rs, key=lambda r: r["E_T"])
        E2 = k / kap
        try:
            t = triple(rs, E2, a * np.sqrt(kap))
            c = chain(rs, E2)
            loop2 = rho_loop(Grid2(rs), E2, 2)
        except ValueError as e:      # second-order energy surface outside the band of tori built
            print(f"E={E:.4f}: skipped ({e})", flush=True)
            continue
        s1 = (t["w03_1st"] + c["w15_1st"]) / 0.2 if np.isfinite(c["w15_1st"]) else t["w03_1st"] / 0.2
        s2 = (t["w03_2nd"] + c["w15_2nd"]) / 0.2 if np.isfinite(c["w15_2nd"]) else t["w03_2nd"] / 0.2
        row = (E, f(2, 5, E), f(1, 5, E), f(2, 4, E), f(1, 4, E), t["Rs_2nd"], t["Ru_2nd"], t["Ts_2nd"], t["Tu_2nd"],
               t["Rs_1st"], t["Ru_1st"], 2 * c["w15_1st"], 2 * c["w15_2nd"], s1, s2, loop2)
        table.append(row)
        print(f"E={E:.4f}: triple 2nd (C(J)): R_s={t['Rs_2nd']:.4f} (HH {row[1]:.4f}) R_u={t['Ru_2nd']:.4f} (HH {row[2]:.4f}) "
              f"T_s={t['Ts_2nd']:.3f} ({row[3]:.3f}) T_u={t['Tu_2nd']:.3f} ({row[4]:.3f}) | 1/5 chain full width "
              f"1st {2 * c['w15_1st']:.2e} 2nd {2 * c['w15_2nd']:.2e} | s_main 1st {s1:.2f} 2nd {s2:.2f} | loop rho 2nd {loop2:.4f}",
              flush=True)
    R = np.array(table)
    np.savetxt(ROOT / "results" / f"second_order_full{SUF7}.txt", R, fmt="%.6g",
               header="E Rs_HH Ru_HH Ts_HH Tu_HH Rs_2 Ru_2 Ts_2 Tu_2 Rs_1 Ru_1 chain15_width_1 chain15_width_2 "
                      "s_main_1 s_main_2 rho_loop_2")
    plot(R)


def plot(R):
    ps.use()
    reg = np.loadtxt(ROOT / "results" / "regular_fraction_hh.txt")
    chaos = lambda E: np.interp(E, reg[:, 0], 1 - reg[:, 1])
    c1, c2 = "#74c476", "#00441b"            # structural member: 1st order light dashed, 2nd order dark solid
    fig, ax = plt.subplots(1, 3, figsize=(17, 5.2), layout="constrained")
    a = ax[0]
    for col, ttl in ((1, "HH periodic orbits (numerical)"), (2, None)):
        a.plot(R[:, 0], R[:, col], "ko", ms=6, label=ttl)
    a.plot(R[:, 0], R[:, 1], "k-", lw=1.2); a.plot(R[:, 0], R[:, 2], "k-", lw=1.2)
    a.plot(R[:, 0], R[:, 9], "*--", color=c1, label="structural member, 1st-order PT (|h₀₃|)")
    a.plot(R[:, 0], R[:, 10], "*--", color=c1)
    a.plot(R[:, 0], R[:, 5], "h-", color=c2, label="structural member, 2nd-order PT (|h₀₃ + C₀₃|(J), H₂)")
    a.plot(R[:, 0], R[:, 6], "h-", color=c2)
    a.text(0.088, 0.55, "stable triple orbit (R > 0)", fontsize=9)
    a.text(0.088, -0.55, "unstable triple orbit (R < 0)", fontsize=9)
    a.axhline(0, color="0.5", lw=0.6)
    a.set(xlabel="HH energy E", ylabel="Greene residue R",
          title="(a) Triple orbits: residues, full one-resonance model")
    a.legend(fontsize=8.5, loc="lower left")
    b = ax[1]
    cw = np.loadtxt(ROOT / "results" / "chain_width_hh.txt")   # scripts/chain_width_hh.py, through island centres
    b.semilogy(cw[:, 0], cw[:, 4], "ko-", ms=7, lw=2, label="HH (numerical; ray through the island centres)")
    b.semilogy(R[:, 0], R[:, 11], "*--", color=c1, label="structural member, 1st-order PT")
    b.semilogy(R[:, 0], R[:, 12], "h-", color=c2, label="structural member, 2nd-order PT (|h + C|)")
    b.set(xlabel="HH energy E", ylabel="full width of the 1/5 chain, Δρ (log scale)",
          title="(b) 1/5 loop chain: full width in rotation number")
    b.legend(fontsize=8.5, loc="lower right")
    c = ax[2]
    c.plot(R[:, 13], chaos(R[:, 0]), "*--", color=c1, label="structural member, 1st-order PT")
    c.plot(R[:, 14], chaos(R[:, 0]), "h-", color=c2, label="structural member, 2nd-order PT")
    c.axvspan(2 / 3, 1, color="0.85", zorder=0, label="Chirikov range 2/3 ≤ s ≤ 1")
    c.set(xlabel="predicted overlap s_main (triple island + 1/5 chain)",
          ylabel="HH chaotic fraction at the same E (numerical)",
          title="(c) Effective Chirikov threshold")
    c.legend(fontsize=8.5, loc="upper left")
    fig.suptitle("Structural member at second order vs HH: triple-orbit stability, the 1/5 chain, and chaos onset",
                 fontsize=12)
    fig.savefig(ps.figpath(f"second_order_full{SUF7}.png"))


if __name__ == "__main__":
    if "--plot" in sys.argv:
        plot(np.loadtxt(ROOT / "results" / f"second_order_full{SUF7}.txt"))
    else:
        main()

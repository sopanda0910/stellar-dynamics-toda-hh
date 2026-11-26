"""Stable/unstable asymmetry of the triple orbits from the full one-resonance
Hamiltonian (instead of the pendulum).

Keeping only the resonant harmonic K = (0,3), the averaged Hamiltonian is
    H(J, psi) = Hbar(J) + 2 |h(J)| cos psi,     psi = 3 theta_2 + arg h,
Hbar = H_T + h_0 (first order) or + H2 (second-order average), h = h_(0,3),
with the J-dependence of both kept (the pendulum freezes them at the resonant
torus). theta_1 is cyclic, so each fixed point cos psi = c = -1 / +1 (stable /
unstable for G > 0) is a periodic orbit of HH, located by
    dH/dJ_2 = 0,   H = E.
At each: fast frequency Omega_1 = dH/dJ_1 (-> period 2 pi / Omega_1),
libration nu^2 = H_pp H_psipsi, with p = J_2/3 (so H_pp = 9 d2H/dJ_2^2) and
H_psipsi = -2 |h| c; rotation number rho = nu / Omega_1; residues sin^2(pi rho)
and -sinh^2(pi rho).

Optionally (--scaleC) |h| is multiplied by the second-order resonant factor
|h + C| / |h| at u = 0 (results/second_order_resonant.txt).
Applied to plain Toda and the structural member, compared with HH.

Writes results/asymmetric_resonance.txt
"""
import pickle
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from resonances import ENERGIES, U, K1_MAX, K2_MAX  # noqa: E402
from second_order import Grid2, rows_of  # noqa: E402

FIT = {round(r[0], 5): r for r in np.loadtxt(ROOT / "results" / "toda_family_fit.txt")}


class Resonant:
    def __init__(self, rows, order, hscale=1.0):
        self.g = g = Grid2(rows, keep_k1_zero=False, u_min=-0.97)
        self.order = order
        A = np.abs(np.array([[t["h"][K1_MAX, K2_MAX + 3] for t in r["rows"]] for r in rows])) * hscale
        self.sA = RectBivariateSpline(g.ET, U, A, kx=3, ky=3)

    def Hbar(self, ET, u):
        g = self.g
        return ET + g.v("h0", ET, u) + (g.v("H2", ET, u) if self.order >= 2 else 0.0)

    def A(self, ET, u):
        return float(self.sA.ev(ET, u))

    def H(self, ET, u, c):
        return self.Hbar(ET, u) + 2 * self.A(ET, u) * c

    def M(self, ET, u):
        g = self.g
        return np.array([[g.v("J1", ET, u, dE=1), g.v("J1", ET, u, du=1)],
                         [g.v("J2", ET, u, dE=1), g.v("J2", ET, u, du=1)]])

    def gradJ(self, f, ET, u):
        hE, hu = 1e-6, 1e-5
        fE = (f(ET + hE, u) - f(ET - hE, u)) / (2 * hE)
        fu = (f(ET, u + hu) - f(ET, u - hu)) / (2 * hu)
        return np.array([fE, fu]) @ np.linalg.inv(self.M(ET, u))

    def fixed_point(self, E, c):
        """Both fixed points lie on u = 0: the mirror symmetry u -> -u maps
        (J1, J2) -> (J1, J1 - J2) and leaves Hbar and |h| invariant, so
        dH/dJ_2 = 0 there exactly. Only the energy condition remains."""
        f = lambda ET: self.H(ET, 0.0, c) - E
        lo, hi = self.g.ET[0], self.g.ET[-1]
        return brentq(f, lo, hi, xtol=1e-14), 0.0

    def orbit(self, E, c):
        ET, u = self.fixed_point(E, c)
        f = lambda e, v: self.H(e, v, c)
        Om = self.gradJ(f, ET, u)
        dJ2 = lambda e, v: self.gradJ(f, e, v)[1]
        H22 = self.gradJ(dJ2, ET, u)[1]
        Hpp = 9 * H22
        Hss = -2 * self.A(ET, u) * c
        nu2 = Hpp * Hss
        return dict(u=u, Om1=Om[0], nu2=nu2, A=self.A(ET, u))


def predict(res, E, scale_T):
    """Stable / unstable residues and periods (periods in HH time units)."""
    out = {}
    for c in (-1.0, +1.0):
        o = res.orbit(E, c)
        rho = np.sqrt(abs(o["nu2"])) / o["Om1"]
        kind = "stable" if o["nu2"] > 0 else "unstable"
        R = np.sin(np.pi * rho) ** 2 if kind == "stable" else -np.sinh(np.pi * rho) ** 2
        out[kind] = dict(R=R, T=2 * np.pi / o["Om1"] / scale_T, u=o["u"])
    return out


def main():
    fam = np.loadtxt(ROOT / "results" / "periodic_families_hh.txt")
    f = lambda k, c, E: float(np.interp(E, fam[fam[:, 0] == k][:, 1], fam[fam[:, 0] == k][:, c]))
    sc = np.loadtxt(ROOT / "results" / "second_order_resonant.txt")
    refs = {"Toda": (pickle.loads((ROOT / "results" / "resonance_rows.pkl").read_bytes()), False),
            "structural": (pickle.loads((ROOT / "results" / "structural_rows.pkl").read_bytes()), True)}
    table = []
    for i, E in enumerate(ENERGIES):
        hh = dict(Rs=f(2, 5, E), Ru=f(1, 5, E), Ts=f(2, 4, E), Tu=f(1, 4, E))
        line = [E, hh["Rs"], hh["Ru"], hh["Ts"], hh["Tu"]]
        msg = [f"E={E:.4f}  HH: R_s={hh['Rs']:.4f} R_u={hh['Ru']:.4f} R_s/|R_u|={hh['Rs'] / -hh['Ru']:.2f} "
               f"T_s={hh['Ts']:.3f} T_u={hh['Tu']:.3f}"]
        for name, (out, struct) in refs.items():
            if struct:
                rs = sorted([o for o in out if abs(o["E"] - E) < 1e-9 and o["rows"] is not None], key=lambda r: r["E_T"])
                a, k = FIT[round(E, 5)][1], FIT[round(E, 5)][2]
                E2, scale = E / k, a * np.sqrt(k)
                hfac = sc[i, 5 + 8 + 1]          # hratio_struct
            else:
                rs, E2, scale = rows_of(E, out), E, 1.0
                hfac = sc[i, 5 + 1]              # hratio_toda
            for lab, order, hs in (("1st", 1, 1.0), ("2nd", 2, hfac)):
                try:
                    p = predict(Resonant(rs, order, hs), E2, scale)
                except Exception as e:
                    msg.append(f"   {name} {lab}: failed ({e})"); line += [np.nan] * 4; continue
                s, u_ = p["stable"], p["unstable"]
                msg.append(f"   {name:10s} {lab}: R_s={s['R']:.4f} R_u={u_['R']:.4f} R_s/|R_u|={s['R'] / -u_['R']:.2f} "
                           f"T_s={s['T']:.3f} T_u={u_['T']:.3f} (u_s={s['u']:+.3f}, u_u={u_['u']:+.3f})")
                line += [s["R"], u_["R"], s["T"], u_["T"]]
        print("\n".join(msg), flush=True)
        table.append(line)
    np.savetxt(ROOT / "results" / "asymmetric_resonance.txt", np.array(table), fmt="%.6g",
               header="E Rs_HH Ru_HH Ts_HH Tu_HH  then for toda-1st, toda-2nd, struct-1st, struct-2nd: Rs Ru Ts Tu")


if __name__ == "__main__":
    main()

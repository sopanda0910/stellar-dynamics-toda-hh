"""H_ref with its island side calibrated on two HH periodic orbits.

H_ref = Hbar(J) + 2A(J) cos 3theta2 is second-order resonant. Against HH's triple orbits, its island side is short by
third-order terms: the barrier 4A is 4-11% low and the island-centre frequency 5-17% low (PLAN.md, "Island-side error
of H_ref"). Here three smooth corrections, even about the resonant torus x = J2 - J1/2 = 0 as the mirror symmetry
requires, are added on the member grid:
    Hbar -> Hbar + a,        A -> (1 + alpha) A exp(-b x^2)
(a constant shift leaves every frequency alone; the Gaussian puts the missing centre curvature into A'' and keeps
it local to the resonance. A quadratic g x^2/2 in Hbar instead fits the same three numbers but shifts the loop
side's rho by +0.007..+0.02, where H_ref was already right to ~5e-4.)
and (a, alpha, b) are fixed per energy by three HH numbers:
    S_ell, S_hyp   reduced actions of the stable (family 2) and unstable (family 1) triple orbits. In H_ref both sit
                   at u = 0 with theta2 fixed, so S = 2 pi J1 sc, with Hbar -/+ 2A = E there.
    rho_c          rotation number at the stable triple, from its residue: cos(2 pi rho_c) = 1 - 2 R.
Nothing else is fitted. Island rho(A) away from the centre, loop-side rho(A), chain positions and widths and the layer
edges are predictions.

Usage: python scripts/calibrated_reference.py --k7      writes results/calibrated_reference.txt, *_E*.pkl
"""
import pickle
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import brentq, fsolve

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
import chaotic_layer as cl  # noqa: E402  (handles --k7)
from resonances import U  # noqa: E402
from todahh.potentials import phi_hh  # noqa: E402

FAM = np.loadtxt(ROOT / "results" / "periodic_families_hh.txt")


# ------------------------------------------------------------------ HH triple orbits
def _rhs(t, w):
    x, y, px, py, _ = w
    return [px, py, -x - 2 * x * y, -y - x * x + y * y, px * px + py * py]


def _ev(t, w):
    return w[0]
_ev.direction = 1


def hh_triple(k, E):
    """Period-1 orbit of family k at energy E: (T, S, trace of the monodromy on the section)."""
    f = FAM[FAM[:, 0] == k]
    z = np.array([np.interp(E, f[:, 1], f[:, 2]), np.interp(E, f[:, 1], f[:, 3])])

    def mp(z):
        w0 = [0, z[0], np.sqrt(2 * (E - phi_hh(0, z[0])) - z[1] ** 2), z[1], 0]
        s = solve_ivp(_rhs, (0, 20), w0, method="DOP853", rtol=1e-12, atol=1e-14, events=_ev)
        i = np.where(s.t_events[0] > 1e-3)[0][0]
        return s.y_events[0][i][[1, 3]], s.t_events[0][i], s.y_events[0][i][4]

    for _ in range(12):
        F = mp(z)[0] - z
        J = np.empty((2, 2))
        for j in range(2):
            d = np.zeros(2); d[j] = 1e-7
            J[:, j] = (mp(z + d)[0] - mp(z - d)[0]) / 2e-7
        if np.abs(F).max() < 1e-12:
            break
        z = z - np.linalg.solve(J - np.eye(2), F)
    _, T, S = mp(z)
    return T, S, np.trace(J)


def hh_targets(E):
    _, Se, tr = hh_triple(2, E)
    _, Sh, _ = hh_triple(1, E)
    return Se, Sh, np.arccos(tr / 2) / (2 * np.pi)


# ------------------------------------------------------------------ calibrated layer
class CalLayer(cl.Layer):
    def __init__(self, rows, E2):
        super().__init__(rows, E2)
        g = self.g
        E2d, U2d = np.meshgrid(g.ET, U, indexing="ij")
        self.Hb0 = g.sp["Hbar"].ev(E2d, U2d)
        self.A0 = g.sp["A"].ev(E2d, U2d)
        self.x = g.q["J2"] - 0.5 * g.q["J1"]
        self.cal = (0.0, 0.0, 0.0)

    def set_cal(self, a, alpha, b):
        g = self.g
        g.sp["Hbar"] = RectBivariateSpline(g.ET, U, self.Hb0 + a, kx=3, ky=3)
        g.sp["A"] = RectBivariateSpline(g.ET, U, (1 + alpha) * self.A0 * np.exp(-b * self.x ** 2), kx=3, ky=3)
        self.cal = (a, alpha, b)

    def triple(self):
        """J1 of H_ref's elliptic (centre) and hyperbolic (separatrix) orbits, and the centre rho."""
        J1s = np.linspace(self.g.q["J1"].min(), self.g.q["J1"].max(), 400)
        c = np.array([self.c0(J) for J in J1s])
        i_sx = np.where(np.diff(np.sign(c - 1)))[0][0]
        i_c = np.where(np.diff(np.sign(c + 1)))[0][0]
        Jsx = brentq(lambda J: self.c0(J) - 1, J1s[i_sx], J1s[i_sx + 1], xtol=1e-15)
        Jc = brentq(lambda J: self.c0(J) + 1, J1s[i_c], J1s[i_c + 1], xtol=1e-15)
        L = self.full_line(Jc)
        # at u = 0 (mirror symmetric line) d^2/dJ2^2 at fixed J1 = (d^2/du^2) / (dJ2/du)^2
        f2 = L["Hbar"].derivative(2)(0.0) - 2 * L["A"].derivative(2)(0.0)
        G = f2 / L["J2"].derivative()(0.0) ** 2
        nu = np.sqrt(abs(G) * 18 * L["A"](0.0))
        Om1 = L["Hb1"](0.0) - 2 * L["A1"](0.0)
        return Jc, Jsx, nu / Om1


def calibrate(E):
    rs = cl.load_rows(E)
    _, a, kap = cl.FIT[round(E, 5)][:3]
    sc = np.sqrt(kap) / a
    L = CalLayer(rs, E / kap)
    Se, Sh, rc = hh_targets(E)
    Jc0, Jsx0, rc0 = L.triple()

    def res(p):
        L.set_cal(p[0] * 1e-4, p[1], p[2])
        Jc, Jsx, r = L.triple()
        return [(2 * np.pi * Jc * sc - Se) * 1e3, (2 * np.pi * Jsx * sc - Sh) * 1e3, (r - rc) * 1e2]

    p, info, ier, msg = fsolve(res, [0.0, 0.0, 0.0], full_output=True, xtol=1e-10)
    L.set_cal(p[0] * 1e-4, p[1], p[2])
    Jc, Jsx, r = L.triple()
    return L, dict(E=E, sc=sc, kap=kap, a=p[0] * 1e-4, alpha=p[1], b=p[2], ok=ier == 1,
                   before=(2 * np.pi * Jc0 * sc, 2 * np.pi * Jsx0 * sc, rc0),
                   after=(2 * np.pi * Jc * sc, 2 * np.pi * Jsx * sc, r), hh=(Se, Sh, rc))


def main():
    lines = []
    for E in cl.LAYER_ENERGIES if hasattr(cl, "LAYER_ENERGIES") else (1 / 12, 0.105, 0.125):
        L, c = calibrate(E)
        lines.append(f"E={E:.4f}: a={c['a']:+.3e} alpha={c['alpha']:+.4f} b={c['b']:+.4e} (converged {c['ok']})")
        for lab, i in (("S_ell", 0), ("S_hyp", 1), ("rho_c", 2)):
            lines.append(f"   {lab}: H_ref {c['before'][i]:.5f} -> {c['after'][i]:.5f}   HH {c['hh'][i]:.5f}")
        print("\n".join(lines[-4:]), flush=True)
        ts, Jsx = L.tori()
        out = dict(cal=c)
        for kind in ("lib", "circ"):
            out[kind] = dict(area=np.array([o["area"] for o in ts[kind]]) * c["sc"],
                             rho=np.array([o["rho"] for o in ts[kind]]))
        (ROOT / "results" / f"calibrated_reference_E{E:.4f}.pkl").write_bytes(pickle.dumps(out))
    (ROOT / "results" / "calibrated_reference.txt").write_text(chr(10).join(lines) + chr(10))


if __name__ == "__main__":
    main()

"""A 'twist-corrected Toda': Toda's Hamiltonian in its own action variables plus
the first- and second-order averages of Delta,

    H_tw(J) = H_T(J) + h_0(J) + H2(J),     ('twist-corrected Toda'; not the resonant H_ref of resonant_reference.py)
    H2(J)    = -1/2 sum_{k != 0} k . d/dJ ( |h_k|^2 / (k . Omega) )
             = -div_J Q,   Q_j = sum_{k in half-plane} k_j |h_k|^2 / (k . Omega).

(Lie transform with generator w = sum h_k e^{ik.theta} / (i k.Omega): the
second-order average is <{H1~, w}>/2, which reduces to the expression above.)
H_tw depends on J only, so it is exactly integrable. It is 'Toda with the
frequencies (the twist) HH actually has', to second order in Delta.

Resonant terms (k whose divisor k.Omega changes sign on the region used) are
left out of H2: they belong to the resonant normal form (pendulums), not to
the averaged Hamiltonian. Here the region is the loop side u = I/I_max in
[U_MIN, 0.97], which contains no resonance with |h_k| above the cut.

Output: rotation number about the loop orbit, rho = Omega_2/(Omega_1+Omega_2)
extrapolated to u -> 1 (as scripts/phase3_summary.py), for H_T, H_T + h_0,
H_T + h_0 + H2, against HH's loop residue.
Also the rotation-number profile along the line p_y = 0 at E = 0.105, 0.125
against the HH measurement from scripts/loop_chains.py.

Writes results/second_order.txt, figures/05_origin_of_chaos/second_order__loop.png, second_order__triple.png
"""
import pickle
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from resonances import ENERGIES, U, K1_MAX, K2_MAX, rows_for, Grid  # noqa: E402
from todahh import plotstyle as ps  # noqa: E402

U_MIN = 0.3


def rows_of(E, out):
    rows = [o for o in out if any(abs(o["E_T"] - x) < 1e-12 for x in rows_for(E))]
    return sorted(rows, key=lambda r: r["E_T"])


class Grid2(Grid):
    """Grid + second-order average H2 on the loop side u >= U_MIN."""

    def __init__(self, rows, keep_k1_zero=True, u_min=U_MIN):
        super().__init__(rows)
        self.sel = U >= u_min - 1e-9
        Us = U[self.sel]
        h = np.array([[t["h"] for t in r["rows"]] for r in rows])[:, self.sel]   # (E, u, k1, k2)
        Om = np.array([[t["Om"] for t in r["rows"]] for r in rows])[:, self.sel]  # (E, u, 2)
        k1 = np.arange(-K1_MAX, K1_MAX + 1)[:, None]
        k2 = np.arange(-K2_MAX, K2_MAX + 1)[None, :]
        half = (k1 > 0) | ((k1 == 0) & (k2 > 0))
        div = k1[None, None] * Om[..., 0, None, None] + k2[None, None] * Om[..., 1, None, None]
        resonant = (np.sign(div).min((0, 1)) != np.sign(div).max((0, 1)))      # changes sign on the region
        use = half & ~resonant
        if not keep_k1_zero:
            use &= (k1 != 0)
        self.n_used, self.n_res = int(use.sum()), int((half & resonant).sum())
        self.h_res_max = float(np.abs(h[..., half & resonant]).max()) if (half & resonant).any() else 0.0
        q = np.where(use, np.abs(h) ** 2 / np.where(use, div, 1.0), 0.0)
        Q1 = (q * k1).sum((2, 3))
        Q2 = (q * k2).sum((2, 3))
        self.Us = Us
        self.sp["Q1"] = RectBivariateSpline(self.ET, Us, Q1, kx=3, ky=3)
        self.sp["Q2"] = RectBivariateSpline(self.ET, Us, Q2, kx=3, ky=3)
        for n in ("J1", "J2", "Om1", "Om2", "OmI1", "OmI2", "h0"):
            self.sp[n + "_s"] = RectBivariateSpline(self.ET, Us, self.q[n][:, self.sel], kx=3, ky=3)
        # H2 = -(dQ1/dJ1 + dQ2/dJ2) on the nodes, then splined
        E2, U2 = np.meshgrid(self.ET, Us, indexing="ij")
        H2 = np.array([self._H2(e, u) for e, u in zip(E2.ravel(), U2.ravel())]).reshape(E2.shape)
        self.sp["H2"] = RectBivariateSpline(self.ET, Us, H2, kx=3, ky=3)

    def dJ(self, name, ET, u):
        """gradient of a splined quantity with respect to (J1, J2)."""
        return np.array(self.d_EI(name, ET, u)) @ self.B(ET, u)

    def _H2(self, ET, u):
        return -(self.dJ("Q1", ET, u)[0] + self.dJ("Q2", ET, u)[1])

    def freqs(self, ET, u, order):
        Om = np.array([self.v("Om1", ET, u), self.v("Om2", ET, u)])
        if order >= 1:
            Om = Om + self.dJ("h0", ET, u)
        if order >= 2:
            Om = Om + self.dJ("H2", ET, u)
        return Om

    def ET_on(self, E, u, order):
        f = lambda ET: ET + (self.v("h0", ET, u) if order >= 1 else 0) + \
            (self.v("H2", ET, u) if order >= 2 else 0) - E
        return brentq(f, self.ET[0], self.ET[-1], xtol=1e-14)


    def hessian_order(self, ET, u, order):
        """d Omega_i / d J_j for H_T (+ h0) (+ H2), by differentiating the
        frequencies splined on the nodes."""
        if not hasattr(self, "_hsp"):
            self._hsp = {}
        if order not in self._hsp:
            E2, U2 = np.meshgrid(self.ET, self.Us, indexing="ij")
            F = np.array([self.freqs(e, u_, order) for e, u_ in zip(E2.ravel(), U2.ravel())])
            self._hsp[order] = [RectBivariateSpline(self.ET, self.Us, F[:, i].reshape(E2.shape), kx=3, ky=3)
                                for i in range(2)]
        rows = []
        Im, dIm = self.imax(ET), self.imax(ET, 1)
        for s in self._hsp[order]:
            fu, fE = s.ev(ET, u, dy=1), s.ev(ET, u, dx=1)
            rows.append([fE - fu * u * dIm / Im, fu / Im])
        return np.array(rows) @ self.B(ET, u)


def triple_prediction(g, E, order):
    """Pendulum about K = (0,3) at the resonant torus u = 0: libration rotation
    number rho = sqrt(2 G |h_K|) / Omega_1, residue sin^2(pi rho)."""
    K = np.array([0, 3])
    ET = g.ET_on(E, 0.0, order)
    G = K @ g.hessian_order(ET, 0.0, order) @ K
    h = g.hk(ET, 0.0, (0, 3))
    Om1 = g.freqs(ET, 0.0, order)[0]
    rho = np.sqrt(2 * abs(G) * h) / Om1
    return G, rho, np.sin(np.pi * rho) ** 2


def rho_profile(g, E, order, us):
    out = []
    for u in us:
        Om = g.freqs(g.ET_on(E, u, order), u, order)
        out.append(Om[1] / Om.sum())
    return np.array(out)


def rho_loop(g, E, order):
    us = np.linspace(0.9, 0.97, 8)
    r = rho_profile(g, E, order, us)
    return np.polyval(np.polyfit(us, r, 2), 1.0)


def main():
    out = pickle.loads((ROOT / "results" / "resonance_rows.pkl").read_bytes())
    loop = np.loadtxt(ROOT / "results" / "loop_rotation.txt")
    rows = []
    grids = {}
    for E in ENERGIES:
        g = Grid2(rows_of(E, out))
        g0 = Grid2(rows_of(E, out), keep_k1_zero=False)
        grids[E] = g
        hh = float(np.interp(E, loop[:, 0], loop[:, 1]))
        r = [rho_loop(g, E, o) for o in (0, 1, 2)] + [rho_loop(g0, E, 2)]
        rows.append((E, hh, *r))
        print(f"E={E:.4f}: rho_loop HH {hh:.4f} | Toda {r[0]:.4f} | +h0 {r[1]:.4f} | +h0+H2 {r[2]:.4f} "
              f"(H2 without k1=0 terms: {r[3]:.4f}) | terms used {g.n_used}, resonant dropped {g.n_res} "
              f"(max |h| {g.h_res_max:.1e})", flush=True)
    R = np.array(rows)
    np.savetxt(ROOT / "results" / "second_order.txt", R, fmt="%.5f",
               header="E rho_loop_HH rho_Toda rho_Toda+h0 rho_Toda+h0+H2 rho_Toda+h0+H2(no_k1=0)")
    # stable triple orbit: pendulum about (0,3) at u = 0 with the twist G of each order
    # (H2 over the whole family, without the resonant k1 = 0 terms)
    fam = np.loadtxt(ROOT / "results" / "periodic_families_hh.txt")
    tri = fam[fam[:, 0] == 2]
    T = []
    for E in ENERGIES:
        g = Grid2(rows_of(E, out), keep_k1_zero=False, u_min=-0.97)
        Rhh = float(np.interp(E, tri[:, 1], tri[:, 5]))
        rho_hh = np.arcsin(np.sqrt(np.clip(Rhh, 0, 1))) / np.pi
        p = [triple_prediction(g, E, o) for o in (0, 1, 2)]
        T.append((E, rho_hh, *[q[1] for q in p], *[q[0] for q in p]))
        print(f"E={E:.4f}: stable-triple libration rho HH {rho_hh:.4f} | " +
              " | ".join(f"order {o}: G={q[0]:.1f} rho={q[1]:.4f}" for o, q in enumerate(p)), flush=True)
    T = np.array(T)
    np.savetxt(ROOT / "results" / "second_order_triple.txt", T, fmt="%.5f",
               header="E rho_triple_HH rho_order0 rho_order1 rho_order2 G_order0 G_order1 G_order2")
    plot(R, grids, T)


def plot(R, grids, T):
    """second_order__loop.png (loop rotation number, 3 panels) and second_order__triple.png
    (libration rotation number about the stable triple orbit)."""
    ps.use()
    ORD = [("s:", "C0", "0th order (Toda, H_T)"),
           ("^--", "C3", "1st-order PT (Toda + h₀)"),
           ("D-", "C2", "2nd-order PT (Toda + h₀ + H₂)")]
    sup2 = ("averaged Hamiltonian H̄(J) = H_T + h₀ + H₂ of plain Toda (exactly integrable) vs "
            "Hénon–Heiles (numerical orbits)")

    # ---------------- loop side
    fig, ax = plt.subplots(1, 3, figsize=(17.5, 5.4), layout="constrained")
    a = ax[0]
    a.plot(R[:, 0], R[:, 1], "ko-", lw=2, label="HH (numerical: loop orbit's residue)")
    for o, (m, c, lab) in enumerate(ORD):
        a.plot(R[:, 0], R[:, 2 + o], m, color=c, label=lab)
    a.set(xlabel="HH energy E", ylabel="rotation number ρ about the loop orbit",
          title="(a) Rotation number of the loop orbit vs energy")
    a.legend(fontsize=8)
    for k, E in enumerate((0.105, 0.125)):
        b = ax[k + 1]
        d = np.load(ROOT / "results" / f"loop_chains_E{E:.5f}.npz")
        b.plot(d["ys"], d["rho"], "k.", ms=2, label="HH (numerical orbits launched on p_y = 0)")
        b.plot(d["ys"], d["rho_T"], ORD[0][0][1:], color="C0", label=ORD[0][2])
        b.plot(d["ys"], d["rho_B"], "--", color="C3", label=ORD[1][2])
        # second order: map each line point through its Toda u, as loop_chains does for rho_B
        g = grids[E]
        us = np.linspace(U_MIN + 0.02, 0.97, 60)
        r2 = rho_profile(g, E, 2, us)
        r1 = rho_profile(g, E, 1, us)
        # place on the line via the first-order curve (rho_B is monotonic in y there)
        ok = np.isfinite(d["rho_B"])
        yb, rb = d["ys"][ok], d["rho_B"][ok]
        o = np.argsort(rb)
        y_of = np.interp(r1, rb[o], yb[o], left=np.nan, right=np.nan)
        b.plot(y_of, r2, "-", color="C2", lw=2, label=ORD[2][2])
        b.set(xlabel="y of the launch point on the line p_y = 0 of the section  (X point → loop orbit)",
              ylabel="rotation number about the loop orbit",
              title=f"({'bc'[k]}) Rotation-number profile across the loop side, HH energy E = {E}",
              ylim=(0, 0.45))
        b.legend(fontsize=8, loc="upper left")
    fig.suptitle("Does second-order averaging fix Toda's loop-orbit frequencies?   Section x = 0, p_x > 0\n"
                 + sup2, fontsize=12)
    fig.savefig(ps.figpath("second_order__loop.png"))
    plt.close(fig)

    # ---------------- stable triple orbit
    fig, d = plt.subplots(figsize=(7.4, 5.4), layout="constrained")
    d.plot(T[:, 0], T[:, 1], "ko-", lw=2, label="HH (numerical: stable triple orbit's residue)")
    for o, (m, c, lab) in enumerate(ORD):
        d.plot(T[:, 0], T[:, 2 + o], m, color=c, label=f"pendulum with the twist of {lab}")
    d.set(xlabel="HH energy E", ylabel="rotation number about the stable triple orbit",
          title="Libration rotation number at the triple-orbit island centre", ylim=(0, 0.52))
    d.legend(fontsize=8, loc="upper left")
    fig.suptitle("Does second-order averaging fix the triple-orbit island's libration frequency?\n"
                 "pendulum model of the (0, 3) resonance on the resonant Toda torus vs HH", fontsize=11)
    fig.savefig(ps.figpath("second_order__triple.png"))
    plt.close(fig)


if __name__ == "__main__":
    main()

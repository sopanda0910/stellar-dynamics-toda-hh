"""The 'ideal' integrable starting point for HH perturbation theory, built and tested.

No known integrable *potential* with HH's 3-fold symmetry exists beyond Toda
(and central potentials), so the ideal reference is built as an integrable
*Hamiltonian* H_fit(J), a function of Toda's actions J only, whose
frequencies are HH's own:

    H_fit(J) = H_T(J) + h_0(J) + H2(J) + c(J),
    c        = sum_i a_i f_i(E_T, u)   (smooth, even in u = I/I_max),

with the coefficients a_i fitted so that on every energy surface H_fit = E the
frequencies (Omega_1 + Omega_2, Omega_2) reproduce those measured on regular HH
orbits (section return frequency 2 pi / <T_return> = Omega_1 + Omega_2 and
rotation number about the loop orbit rho = Omega_2 / (Omega_1 + Omega_2);
both checked on Toda itself). Each HH orbit is placed on the torus with its
orbit-averaged Henon integral <I> (= the first-order invariant).

The perturbation is then Delta minus its average; its resonant Fourier
coefficients h_K are the Toda ones. Predictions that are NOT fitted:
  * stable / unstable triple-orbit residues: pendulum about K = (0,3) at u = 0
    with the twist G_fit = K . dOmega_fit/dJ . K (u = 0 lies inside the HH
    island, where no HH tori exist: G_fit is an extrapolation of HH's
    frequency profile into the resonance);
  * period of the stable triple orbit 2 pi / Omega_1,fit(u = 0);
  * width of the triple-orbit island (first-order width x sqrt(G_1 / G_fit));
  * width of the 1/5 loop chain in rotation-number units,
    4 sqrt(2 G |h_K|) |d rho / d(K.Omega)|.
Compared with HH, Toda first order, Toda + second-order average, and the
oscillator normal form N = 6, 8, 10 (results/stability_compare.txt).

Writes results/fitted_reference.txt, results/fitted_reference_freq.npz,
(no figure; its numbers are plotted in figures/06_structural_member/reference_comparison.png)
"""
import pickle
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq, least_squares

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from resonances import ENERGIES, rows_for  # noqa: E402
from second_order import Grid2, rows_of  # noqa: E402
from todahh import fastint  # noqa: E402
from todahh.potentials import phi_hh, henon_integral  # noqa: E402
from todahh import plotstyle as ps  # noqa: E402

N_ORB, T_RUN = 90, 2000.0
FAM = np.loadtxt(ROOT / "results" / "periodic_families_hh.txt")


def fam(f, E, col):
    t = FAM[FAM[:, 0] == f]
    return float(np.interp(E, t[:, 1], t[:, col]))


# ---------------------------------------------------------------- HH data
def hh_frequencies(E):
    """Regular orbits launched on p_y = 0 between the X point and the loop centre."""
    yc, yX = fam(0, E, 2), fam(1, E, 2)
    ys = np.linspace(yX + 0.03 * (yc - yX), yc - 0.003, N_ORB)
    w0 = np.array([[0.0, y, np.sqrt(2 * (E - phi_hh(0.0, y))), 0.0] for y in ys])
    fastint.R_ESCAPE = 2.0
    r = fastint.run(w0, T_RUN, pot="hh", tangent=True, record_sos=True)
    k, t, y, py = r["sos"]
    out = []
    for i in range(N_ORB):
        if not np.isfinite(r["sali_min"][i]) or r["sali_min"][i] < 1e-6:
            continue                      # chaotic (or sticky): no torus
        s = k == i
        o = np.argsort(t[s])
        ti, yi, pi = t[s][o], y[s][o], py[s][o]
        if len(ti) < 50:
            continue
        a = np.unwrap(np.arctan2(pi, yi - yc))
        rho = abs(a[-1] - a[0]) / (2 * np.pi * (len(a) - 1))
        Osum = 2 * np.pi / np.diff(ti).mean()
        px = np.sqrt(np.maximum(2 * (E - phi_hh(0.0, yi)) - pi ** 2, 0))
        Ibar = henon_integral(np.column_stack([0 * yi, yi, px, pi])).mean()
        out.append((ys[i], Ibar, Osum, rho))
    return np.array(out)


# ---------------------------------------------------------------- model
def basis(x, u):
    """c = sum a_i f_i ; x = (E_T - E0) / E0^2. Returns f, df/dx, df/du (3, nb)."""
    u2 = u * u
    f = np.array([u2, u2 * u2, u2 ** 3, x, x * u2, x * u2 * u2])
    fx = np.array([0, 0, 0, 1, u2, u2 * u2])
    fu = np.array([2 * u, 4 * u ** 3, 6 * u ** 5, 0, 2 * x * u, 4 * x * u ** 3])
    return f, fx, fu


class Model:
    def __init__(self, g, E0):
        self.g, self.E0 = g, E0
        self.a = np.zeros(6)

    def H(self, ET, u):
        f, _, _ = basis((ET - self.E0) / self.E0 ** 2, u)
        return ET + self.g.v("h0", ET, u) + self.g.v("H2", ET, u) + self.a @ f

    def Om(self, ET, u):
        g = self.g
        _, fx, fu = basis((ET - self.E0) / self.E0 ** 2, u)
        cE, cu = self.a @ fx / self.E0 ** 2, self.a @ fu
        Im, dIm = g.imax(ET), g.imax(ET, 1)
        dc = np.array([cE - cu * u * dIm / Im, cu / Im]) @ g.B(ET, u)
        return g.freqs(ET, u, 2) + dc

    def ET_on(self, E, u):
        lo, hi = self.g.ET[0], self.g.ET[-1]
        return brentq(lambda ET: self.H(ET, u) - E, lo, hi, xtol=1e-14)

    def torus_of(self, E, Ibar):
        """(E_T, u) of the torus with H_fit = E and Toda-Henon integral Ibar."""
        u = np.clip(Ibar / self.g.imax(E), -0.97, 0.97)
        for _ in range(5):
            ET = self.ET_on(E, u)
            u = np.clip(Ibar / self.g.imax(ET), -0.97, 0.97)
        return ET, u

    def hessian(self, ET, u, h=1e-4):
        """dOmega/dJ by central differences in (E_T, I), chain rule to J."""
        g = self.g
        Im = g.imax(ET)
        I = u * Im
        def Om_EI(E_, I_):
            return self.Om(E_, I_ / g.imax(E_))
        dE = h * self.E0 ** 2
        dI = h * Im
        D = np.column_stack([(Om_EI(ET + dE, I) - Om_EI(ET - dE, I)) / (2 * dE),
                             (Om_EI(ET, I + dI) - Om_EI(ET, I - dI)) / (2 * dI)])
        return D @ g.B(ET, u)


def fit(model, data):
    """data rows: (E_HH, Ibar, Osum, rho)."""
    def resid(a):
        model.a = a
        r = []
        for E, Ib, Os, rho in data:
            try:
                ET, u = model.torus_of(E, Ib)
            except ValueError:
                r += [5.0, 5.0]
                continue
            Om = model.Om(ET, u)
            r += [(Om.sum() - Os) / 2e-3, (Om[1] / Om.sum() - rho) / 2e-3]
        return np.array(r)
    sol = least_squares(resid, np.zeros(6), loss="soft_l1", f_scale=1.0, x_scale=1e-3 * np.ones(6))
    model.a = sol.x
    return sol


# ---------------------------------------------------------------- predictions
def triple(model, E, which):
    """Pendulum about K = (0,3) at u = 0 for the reference 'which'."""
    g = model.g
    K = np.array([0, 3])
    if which == "fit":
        ET = model.ET_on(E, 0.0)
        M = model.hessian(ET, 0.0)
        Om1 = model.Om(ET, 0.0)[0]
    else:
        order = {"toda1": 1, "toda2": 2}[which]
        ET = g.ET_on(E, 0.0, order)
        M = g.hessian_order(ET, 0.0, order)
        Om1 = g.freqs(ET, 0.0, order)[0]
    G = K @ M @ K
    h = g.hk(ET, 0.0, (0, 3))
    rho = np.sqrt(2 * abs(G) * h) / Om1
    return dict(G=G, rho=rho, R_s=np.sin(np.pi * rho) ** 2, R_u=-np.sinh(np.pi * rho) ** 2,
                T=2 * np.pi / Om1)


def chain_gap(model, E, K, which):
    """Width of the K-resonance chain in rotation-number units."""
    g = model.g
    K = np.array(K)
    us = np.linspace(0.2, 0.97, 300)
    if which == "fit":
        ETs = np.array([model.ET_on(E, u) for u in us])
        Om = np.array([model.Om(e, u) for e, u in zip(ETs, us)])
    else:
        ETs = np.array([g.ET_on(E, u, 1) for u in us])
        Om = np.array([g.freqs(e, u, 1) for e, u in zip(ETs, us)])
    s = Om @ K
    z = np.nonzero(np.sign(s[:-1]) != np.sign(s[1:]))[0]
    if not len(z):
        return dict(u=np.nan, gap=np.nan, rho=np.nan)
    i = z[-1]
    f = s[i] / (s[i] - s[i + 1])
    u_r = us[i] + f * (us[i + 1] - us[i])
    ET_r = ETs[i] + f * (ETs[i + 1] - ETs[i])
    if which == "fit":
        M = model.hessian(ET_r, u_r)
    else:
        M = g.hessian(ET_r, u_r)
    G = K @ M @ K
    h = g.hk(ET_r, u_r, tuple(K))
    rho = Om[:, 1] / Om.sum(1)
    drho_ds = np.gradient(rho, us)[i] / np.gradient(s, us)[i]
    return dict(u=u_r, gap=4 * np.sqrt(2 * abs(G) * h) * abs(drho_ds), rho=rho[i], G=G, h=h)


# ---------------------------------------------------------------- main
def main():
    out = pickle.loads((ROOT / "results" / "resonance_rows.pkl").read_bytes())
    rows, freq = [], {}
    for E in ENERGIES:
        g = Grid2(rows_of(E, out), keep_k1_zero=False, u_min=-0.97)
        m = Model(g, E)
        data = []
        for dE in (-0.3, 0.0, 0.3):
            Eh = E + dE * E ** 2
            d = hh_frequencies(Eh)
            data += [(Eh, *r[1:]) for r in d]
            freq[f"{E:.5f}_{dE:+.1f}"] = d
        data = np.array(data)
        sol = fit(m, data)
        res = sol.fun.reshape(-1, 2) * 2e-3
        print(f"E={E:.4f}: {len(data)} HH tori, fit rms: Omega_sum {np.sqrt(np.mean(res[:, 0] ** 2)):.1e}, "
              f"rho {np.sqrt(np.mean(res[:, 1] ** 2)):.1e} (median |.| {np.median(np.abs(res[:, 1])):.1e}); "
              f"a = {np.round(sol.x, 5)}", flush=True)
        # unfitted reference: same data against Toda+h0 and Toda+h0+H2 (a = 0)
        a_fit = m.a.copy(); m.a = np.zeros(6)
        res2 = []
        for Eh, Ib, Os, rho in data:
            try:
                ET, u = m.torus_of(Eh, Ib)
            except ValueError:
                continue
            Om = m.Om(ET, u); res2.append(Om[1] / Om.sum() - rho)
        m.a = a_fit
        t = {w: triple(m, E, w) for w in ("toda1", "toda2", "fit")}
        c = {w: chain_gap(m, E, (1, -4), w) for w in ("toda1", "fit")} if E >= 0.1 else None
        print(f"   rho rms with a = 0 (Toda + h0 + H2): {np.sqrt(np.mean(np.square(res2))):.1e}")
        print("   triple: " + " | ".join(f"{w}: G={v['G']:.1f} rho={v['rho']:.4f} R_s={v['R_s']:.4f} "
                                         f"R_u={v['R_u']:.4f} T={v['T']:.3f}" for w, v in t.items()), flush=True)
        if c:
            print("   1/5 chain: " + " | ".join(f"{w}: u={v['u']:.3f} rho={v['rho']:.4f} G={v.get('G', np.nan):.2f} "
                                             f"gap={v['gap']:.2e}" for w, v in c.items()), flush=True)
        rows.append((E, np.sqrt(np.mean(res[:, 1] ** 2)), np.sqrt(np.mean(np.square(res2))),
                     *[t[w][k] for w in ("toda1", "toda2", "fit") for k in ("G", "rho", "R_s", "R_u", "T")],
                     *([c["toda1"]["gap"], c["fit"]["gap"], c["fit"]["u"]] if c else [np.nan] * 3)))
    np.savetxt(ROOT / "results" / "fitted_reference.txt", np.array(rows), fmt="%.6g",
               header="E rho_rms_fit rho_rms_toda2 " +
                      " ".join(f"{k}_{w}" for w in ("toda1", "toda2", "fit") for k in ("G", "rho", "Rs", "Ru", "T")) +
                      " gap15_toda1 gap15_fit u15_fit")
    np.savez(ROOT / "results" / "fitted_reference_freq.npz", **freq)


if __name__ == "__main__":
    main()

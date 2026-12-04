"""Second-order chain amplitudes about the resonant reference H_ref.

Continues scripts/chaotic_layer.py. In H_ref's own action-angle variables (I1 = J1, I2; phi1, phi)
the integrability-breaking remainder is R1 = sum_k V_k(I) e^{i k.phi}, k = (m, n), m != 0
(V_k from projecting sum_{k1 != 0} h_k e^{i k.theta} onto H_ref's tori). A Lie transform with
generator W = sum_{k nonres} V_k / (i D_k) e^{i k.phi},  D_k = m Omega1' + n nu, leaves at second
order, for a chain K = (M, N) (D_K = 0),

    V2_K = (i/2) sum_{k + k' = K} [ V_k (k . d_I w_k') - w_k' (k' . d_I V_k) ],   w_k = V_k / (i D_k),

summed over pairs with m, m' in {+-1, +-2, +-3}. The m = 0 second-order average is NOT added: it
is what Hbar_2 and C_03 already put into H_ref (the m = 0 part of R, -Hbar_2 - 2 C_03 cos 3theta2,
cancels it). Pairs with a near-resonant divisor |D_k| < C_DIV nu (the neighbouring chains themselves)
are left out.

Derivatives with respect to the actions come from neighbouring orbits:
d/dI1|_I2 = d/dJ1|_E + Omega1' d/dE|_J1,   d/dI2|_I1 = nu d/dE|_J1.
This needs angle origins consistent from torus to torus, so every orbit starts on the reversal-
symmetry line (theta1 = 0 and a turning point of u at theta2 = 0 or pi/3); V_k are then real.

Chain widths and the layer edge as in chaotic_layer.py, with |V1 + V2| in place of |V1|.
Writes results/second_order_layer_E*.pkl, results/second_order_layer.txt, figures/07_.../second_order_layer[_cal]__{loop,island}.png
Usage: python scripts/second_order_layer.py [--plot] [--k7] [--cal]   (--k7: k1 <= 7 harmonics, outputs *_k7*;
       --cal: H_ref calibrated on the HH triple orbits, scripts/calibrated_reference.py, outputs *_cal*)
"""
import pickle
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
import chaotic_layer as cl  # noqa: E402
from chaotic_layer import Layer, layer_edge, hh_edge, hh_chain_gap, hh_crossing_gap, Q_MAX, SUF, load_rows  # noqa: E402
from resonant_reference import ENERGIES, FIT  # noqa: E402
from todahh import plotstyle as ps  # noqa: E402

NT = 4096
C_DIV = 0.5
MMAX = cl.K1_MAX
# pairs (m, m') with m + m' = M, both nonzero harmonics of R (|m|, |m'| <= MMAX)
PAIRS = {M: [(m, M - m) for m in range(-MMAX, MMAX + 1) if m != 0 and M - m != 0 and abs(M - m) <= MMAX]
         for M in range(1, MMAX + 1)}


CAL = "--cal" in sys.argv
if CAL:
    SUF = SUF + "_cal"


def apply_cal(lay, E):
    """Island-side calibration of H_ref (scripts/calibrated_reference.py): Hbar + a, (1 + alpha) A exp(-b x^2)."""
    from scipy.interpolate import RectBivariateSpline as RBS
    from resonances import U as UU
    c = pickle.loads((ROOT / "results" / f"calibrated_reference_E{E:.4f}.pkl").read_bytes())["cal"]
    g = lay.g
    E2d, U2d = np.meshgrid(g.ET, UU, indexing="ij")
    x = g.q["J2"] - 0.5 * g.q["J1"]
    Hb, A = g.sp["Hbar"].ev(E2d, U2d), g.sp["A"].ev(E2d, U2d)
    g.sp["Hbar"] = RBS(g.ET, UU, Hb + c["a"], kx=3, ky=3)
    g.sp["A"] = RBS(g.ET, UU, (1 + c["alpha"]) * A * np.exp(-c["b"] * x ** 2), kx=3, ky=3)


class Layer2(Layer):
    def orbit_sym(self, J1, E):
        """One period from the symmetric point. V[m] (m = 1..3): coefficients of e^{i n phi}, phi = nu t."""
        a = self.action(J1, E)
        if a is None:
            return None
        kind = a[0]
        L = self.full_line(J1)
        J2p, Hbp, Ap = L["J2"].derivative(), L["Hbar"].derivative(), L["A"].derivative()

        def rhs(t, y):
            u, th2, _ = y
            A = L["A"](u); jp = J2p(u)
            c3, s3 = np.cos(3 * th2), np.sin(3 * th2)
            return [6 * A * s3 / jp, (Hbp(u) + 2 * Ap(u) * c3) / jp, L["Hb1"](u) + 2 * L["A1"](u) * c3]

        if kind == "lib":
            y0 = [a[2], np.pi / 3, 0.0]                    # u turning point on the island's symmetry line
            s0 = np.sign(rhs(0, y0)[1])
            ev = lambda t, y: (y[1] - np.pi / 3) * s0
            ev.direction = 1
        else:
            y0 = [a[2][0], 0.0, 0.0]                       # u = u_lo at theta2 = 0 (hyperbolic-point line)
            ev = lambda t, y: abs(y[1]) - 2 * np.pi
            ev.direction = 1
        t_end, T = 300.0, None
        while T is None and t_end < 1e6:
            s = solve_ivp(rhs, (0, t_end), y0, method="DOP853", rtol=1e-11, atol=1e-13, events=ev, dense_output=True)
            te = s.t_events[0][s.t_events[0] > 1e-6]
            if len(te):
                T = te[0]
            t_end *= 3
        if T is None:
            return None
        t = np.arange(NT) * T / NT
        u, th2, th1 = s.sol(t)
        nu = 2 * np.pi / T
        Om1 = s.sol(T)[2] / T
        dth1 = th1 - Om1 * t
        V = {}
        for m in range(1, MMAX + 1):
            F = sum(L["h"][(mm, k2)](u) * np.exp(1j * k2 * th2) for (mm, k2) in self.hk if mm == m)
            V[m] = np.fft.fft(F * np.exp(1j * m * dth1)) / NT
            if kind == "lib":
                # the island's reversal symmetry is theta -> (2pi/3 - theta1, 2pi/3 - theta2): its fixed line
                # has theta1 = pi/3, so measure phi1 from there (makes V real)
                V[m] = V[m] * np.exp(1j * m * np.pi / 3)
        if kind == "lib":
            area, wt, rho = 2 * np.pi * a[1], Om1, nu / Om1
        else:
            area, wt, rho = 2 * np.pi * (J1 - a[1]), Om1 + nu, nu / (Om1 + nu)
        return dict(kind=kind, J1=J1, area=area, nu=nu, Om1=Om1, wt=wt, rho=rho, V=V)

    def torus2(self, J1, Jsx):
        """Orbit plus d/dI of V and of the frequencies, from four neighbouring orbits."""
        E = self.E2
        o = self.orbit_sym(J1, E)
        if o is None:
            return None
        dJ = min(2e-5 * J1, 0.2 * abs(J1 - Jsx))
        dE = dJ * o["Om1"]
        nb = [self.orbit_sym(J1 - dJ, E), self.orbit_sym(J1 + dJ, E),
              self.orbit_sym(J1, E - dE), self.orbit_sym(J1, E + dE)]
        if any(x is None or x["kind"] != o["kind"] for x in nb):
            return None
        dJ1 = lambda f: (f(nb[1]) - f(nb[0])) / (2 * dJ)
        dEE = lambda f: (f(nb[3]) - f(nb[2])) / (2 * dE)
        g1 = lambda f: dJ1(f) + o["Om1"] * dEE(f)          # d/dI1 at fixed I2
        g2 = lambda f: o["nu"] * dEE(f)                     # d/dI2 at fixed I1
        o["G1"] = {m: g1(lambda x: x["V"][m]) for m in range(1, MMAX + 1)}
        o["G2"] = {m: g2(lambda x: x["V"][m]) for m in range(1, MMAX + 1)}
        o["dOm1"] = np.array([g1(lambda x: x["Om1"]), g2(lambda x: x["Om1"])])
        o["dnu"] = np.array([g1(lambda x: x["nu"]), g2(lambda x: x["nu"])])
        o["sym"] = float(o["dOm1"][1] / o["dnu"][0])        # Hessian symmetry check (should be 1)
        return o


def coef(o, key, m, n):
    """V_k (key 'V'), dV/dI1 ('G1'), dV/dI2 ('G2') for k = (m, n), n an int array; m may be negative."""
    if m > 0:
        return o[key][m][n % NT]
    return np.conj(o[key][-m][(-n) % NT])


def V2(o, M, N, nmax=900):
    """Second-order coefficient of e^{i(M phi1 + N phi)} (M = 1..3)."""
    Om, nu = o["Om1"], o["nu"]
    tot = 0j
    for m, mp in PAIRS[M]:
        n = np.arange(-nmax, nmax + 1)
        npr = N - n
        D, Dp = m * Om + n * nu, mp * Om + npr * nu
        ok = (np.abs(D) > C_DIV * nu) & (np.abs(Dp) > C_DIV * nu)
        n, npr, D, Dp = n[ok], npr[ok], D[ok], Dp[ok]
        Vk, Vkp = coef(o, "V", m, n), coef(o, "V", mp, npr)
        g1k, g2k = coef(o, "G1", m, n), coef(o, "G2", m, n)
        g1p, g2p = coef(o, "G1", mp, npr), coef(o, "G2", mp, npr)
        dDp1 = mp * o["dOm1"][0] + npr * o["dnu"][0]
        dDp2 = mp * o["dOm1"][1] + npr * o["dnu"][1]
        w = Vkp / (1j * Dp)
        dw1 = g1p / (1j * Dp) - Vkp * dDp1 / (1j * Dp ** 2)
        dw2 = g2p / (1j * Dp) - Vkp * dDp2 / (1j * Dp ** 2)
        tot += 0.5j * np.sum(Vk * (m * dw1 + n * dw2) - w * (mp * g1k + npr * g2k))
    return tot


def chain_list(kind, rho_lo, rho_hi):
    out = []
    for q in range(2, Q_MAX + 1):
        for p in (1, 2, 3):
            if np.gcd(p, q) > 1 or not (rho_lo < p / q < rho_hi):
                continue
            Ks = []
            for j in range(1, MMAX + 1):
                M = j * p
                if M > MMAX:
                    break
                N = -(j * q) if kind == "lib" else -(j * (q - p))
                if kind == "lib" or (M + N) % 3 == 0:     # 3-fold rule: circulating (loop-side) tori only
                    Ks.append((M, N))
            if Ks:
                out.append((p, q, Ks))
    return out


def chains2(ts, kind, sc):
    A = np.array([o["area"] for o in ts]); rho = np.array([o["rho"] for o in ts]); wt = np.array([o["wt"] for o in ts])
    i = np.argsort(A); A, rho, wt = A[i], rho[i], wt[i]; ts = [ts[j] for j in i]
    sp = CubicSpline(A, rho); dsp = sp.derivative()
    out = []
    for p, q, Ks in chain_list(kind, rho.min(), rho.max()):
        # first crossing on a dense grid (rho(A) need not be monotone, e.g. the 0.125 island)
        ag = np.linspace(A[0], A[-1], 4000); fg = sp(ag) - p / q
        ix = np.where(np.diff(np.sign(fg)) != 0)[0]
        if not len(ix):
            continue
        As = brentq(lambda a: sp(a) - p / q, ag[ix[0]], ag[ix[0] + 1])
        w = float(np.interp(As, A, wt)); d = abs(dsp(As))
        best = prim = None
        for (M, N) in Ks:
            v1 = np.array([coef(t, "V", M, np.array([N]))[0] for t in ts])
            v2 = np.array([V2(t, M, N) for t in ts])
            # V real up to numerical noise (symmetric origins): interpolate the real parts, keep the sign
            V1 = float(np.interp(As, A, v1.real)); V2_ = float(np.interp(As, A, v2.real))
            im = float(np.interp(As, A, np.abs(v1.imag) + np.abs(v2.imag)))
            c = dict(p=p, q=q, A=As * sc, mn=(M, N), V1=V1, V2=V2_, im=im,
                     dA1=4 * np.sqrt(np.pi * abs(V1) / (w * d)) * sc,
                     dA=4 * np.sqrt(np.pi * abs(V1 + V2_) / (w * d)) * sc)
            if best is None or c["dA"] > best["dA"]:
                best = c
            if M == p:                     # the primary (j = 1) harmonic of this chain
                prim = c
        if best is not None and prim is not None:
            best = dict(best, mn_m1=prim["mn"], dA1_m1=prim["dA1"], dA_m1=prim["dA"])
        out.append(best)
    return out, A[-1] * sc


def primaries(ch, key):
    """Chains for the 2/3 rule: each chain with its own primary (j = 1) harmonic and that harmonic's width.
    Using the dominant harmonic instead drops 1/q chains whose (2, N) second-order term overtakes the
    m = 1 term near the separatrix, and then the cascade from the separatrix never starts."""
    out = []
    for c in ch:
        if "mn_m1" in c:
            out.append(dict(c, mn=c["mn_m1"], dA=c[key + "_m1"]))
        else:                              # pkl files written before the m = 1 widths were stored
            out.append(dict(c, dA=c[key]))
    return out


def build(E):
    rs = load_rows(E)
    _, a, kap = FIT[round(E, 5)][:3]
    lay = Layer2(rs, E / kap)
    if CAL:
        apply_cal(lay, E)
    sc = np.sqrt(kap) / a
    # torus sample: same J1 placement as chaotic_layer.tori, via its separatrix search
    g = lay.g
    J1s = np.linspace(g.q["J1"].min(), g.q["J1"].max(), 400)
    c = np.array([lay.c0(J) for J in J1s])
    i_sx = np.where(np.diff(np.sign(c - 1)))[0][0]; i_c = np.where(np.diff(np.sign(c + 1)))[0][0]
    Jsx = brentq(lambda J: lay.c0(J) - 1, J1s[i_sx], J1s[i_sx + 1], xtol=1e-15)
    Jc = brentq(lambda J: lay.c0(J) + 1, J1s[i_c], J1s[i_c + 1], xtol=1e-15)
    sgn = np.sign(Jsx - Jc)
    far, step = Jsx, abs(Jsx - Jc)
    while lay.action(far + sgn * step * 0.05, lay.E2) is not None and abs(far - Jsx) < 50 * step:
        far += sgn * step * 0.05
    xs = np.concatenate([np.geomspace(1e-5, 1e-2, 24), np.linspace(1e-2, 1, 40)[1:]])
    res = dict(E=E, sc=sc)
    for kind in ("lib", "circ"):
        ts = []
        for x in xs:
            J = Jsx - sgn * x * step * 0.999 if kind == "lib" else Jsx + sgn * x * abs(far - Jsx) * 0.999
            o = lay.torus2(J, Jsx)
            if o is not None and o["kind"] == kind:
                ts.append(o)
        ch, A_sx = chains2(ts, kind, sc)
        res[kind] = dict(ch=ch, A_sx=A_sx, area=np.array([o["area"] for o in ts]) * sc,
                         rho=np.array([o["rho"] for o in ts]), sym=np.array([o["sym"] for o in ts]),
                         imV=max(float(np.abs(o["V"][1].imag).max() / np.abs(o["V"][1]).max()) for o in ts))
    return res


def report(r):
    E = r["E"]
    H = np.load(ROOT / "results" / f"hh_rho_area_E{E:.4f}.npz")["rows"]
    L = [f"===== E = {E:.4f}"]
    for kind, code, lab in (("circ", 0, "loop side"), ("lib", 1, "island")):
        R = r[kind]
        h = H[H[:, 0] == code]
        A_cut = 2 * R["A_sx"] if kind == "lib" else 1.5 * R["A_sx"]
        e_hh, plats, free = hh_edge(h, A_cut)
        reached = R["rho"].min() < 0.06
        L.append(f"-- {lab}: H_ref separatrix area {R['A_sx']:.4f}"
                 + ("" if reached else "  [H_ref tori leave the grid before the separatrix]")
                 + f";  Hessian symmetry {np.median(R['sym']):.4f};  max |Im V|/|V| {R['imV']:.1e}")
        for order, key in ((1, "dA1"), (2, "dA")):
            # a chain labelled by a (2, N) harmonic has ~zero first-order width there; its primary harmonic has not
            ch = [dict(c, dA=max(c[key], c.get(key + "_m1", 0.0))) for c in R["ch"]]
            e1, b1 = layer_edge(ch, R["A_sx"], 1.0)
            e2, b2 = layer_edge(primaries(R["ch"], key), R["A_sx"], 2 / 3)
            L.append(f"   order {order}: last regular torus  overlap {e1:.4f}   2/3 rule {e2:.4f}"
                     + (f" (chain {b2['p']}/{b2['q']})" if b2 else ""))
        L.append(f"   HH last unlocked regular torus {e_hh:.4f}")
        L.append("   p/q   (M,N)      A_ref   V1         V2         full width 1st -> 2nd  (2/pi x 2nd) | HH area gap at"
                 " unlocked-rho crossing [gap around the p/q plateau, if the plateau sits at the crossing]")
        pl = {(p, q): (a, b) for p, q, a, b, n in plats}
        for c in R["ch"]:
            if max(c["dA"], c["dA1"]) < 2e-3 and c["q"] > 10:
                continue
            t = (f"   {c['p']}/{c['q']:<3d} {str(c['mn']):10s} {c['A']:.4f}  {c['V1']:+.2e}  {c['V2']:+.2e}"
                 f"  {2 * c['dA1']:.4f} -> {2 * c['dA']:.4f}  ({4 * c['dA'] / np.pi:.4f})")
            lo, hi = hh_crossing_gap(free, c["p"] / c["q"])
            if np.isfinite(lo):
                t += f" | {hi - lo:.4f}"
                if (c["p"], c["q"]) in pl:
                    a, b = pl[(c["p"], c["q"])]
                    if a < hi + 0.005 and b > lo - 0.005:      # plateau at the crossing, not a stray chain orbit
                        l2, h2 = hh_chain_gap(free, a, b)
                        t += f" [{h2 - l2:.4f}]"
            if c["A"] + c["dA"] > R["A_sx"]:
                t += "   [reaches separatrix: series not valid]"
            L.append(t)
    return L


def main():
    lines = []
    only = [float(a.split('=')[1]) for a in sys.argv if a.startswith('--E=')]
    for E in ENERGIES:
        if only and min(abs(E - x) for x in only) > 1e-3:
            lines += report(pickle.loads((ROOT / "results" / f"second_order_layer{SUF}_E{E:.4f}.pkl").read_bytes()))
            continue
        r = build(E)
        (ROOT / "results" / f"second_order_layer{SUF}_E{E:.4f}.pkl").write_bytes(pickle.dumps(r))
        rep = report(r)
        print("\n".join(rep), flush=True)
        lines += rep
    (ROOT / "results" / f"second_order_layer{SUF}.txt").write_text("\n".join(lines) + "\n")
    plot()


def plot():
    """Two figures, one per side of the triple separatrix:
    second_order_layer[_cal]__loop and second_order_layer[_cal]__island (+ _k7 under --k7)."""
    ps.use()
    rs = {E: pickle.loads((ROOT / "results" / f"second_order_layer{SUF}_E{E:.4f}.pkl").read_bytes()) for E in ENERGIES}
    stem = "second_order_layer" + ("_cal" if CAL else "")
    k7 = "_k7" if cl.K7 else ""
    ref = r"calibrated $H_\mathrm{ref}$ (3 HH inputs)" if CAL else r"$H_\mathrm{ref}$ (resonant, 2nd order)"
    for kind, code, part, lab, centre in (("circ", 0, "loop", "loop side of the triple separatrix", "loop orbit"),
                                          ("lib", 1, "island", "inside the triple-orbit island", "stable triple orbit")):
        fig, ax = plt.subplots(1, len(ENERGIES), figsize=(5.6 * len(ENERGIES), 5.2), layout="constrained")
        for j, E in enumerate(ENERGIES):
            r = rs[E]
            H = np.load(ROOT / "results" / f"hh_rho_area_E{E:.4f}.npz")["rows"]
            a = ax[j]; R = r[kind]
            h = H[H[:, 0] == code]
            A_cut = 2 * R["A_sx"] if kind == "lib" else 1.5 * R["A_sx"]
            e_hh, _, _ = hh_edge(h, A_cut)
            hl = h[h[:, 2] < A_cut]
            a.plot(hl[:, 2], hl[:, 1], ".", color="0.35", ms=3, label="HH regular orbits (numerical)")
            o = np.argsort(R["area"])
            a.plot(R["area"][o], R["rho"][o], "-", color="#00441b", lw=1.5, label=ref + " tori")
            for c in R["ch"]:
                y = c["p"] / c["q"]
                if c["dA1"] > 2e-4:
                    a.plot([c["A"] - c["dA1"], c["A"] + c["dA1"]], [y + 0.003, y + 0.003], "-", color="C0", lw=2,
                           alpha=0.8, solid_capstyle="butt")
                if c["dA"] > 2e-4:
                    bad = c["A"] + c["dA"] > R["A_sx"]          # same test as the report: series not valid
                    a.plot([c["A"] - c["dA"], c["A"] + c["dA"]], [y - 0.003, y - 0.003], "-", color="C3", lw=2,
                           alpha=0.18 if bad else 0.8, solid_capstyle="butt")
            a.plot([], [], "-", color="C0", lw=2, label="p/q chain full width, 1st order about the reference")
            a.plot([], [], "-", color="C3", lw=2, label="p/q chain full width, 2nd order about the reference")
            a.plot([], [], "-", color="C3", lw=2, alpha=0.18,
                   label="2nd order, chain reaches the separatrix (series not valid)")
            if R["rho"].min() < 0.06:
                for key, col, nm in (("dA1", "C0", "1st"), ("dA", "C3", "2nd")):
                    e, _ = layer_edge(primaries(R["ch"], key), R["A_sx"], 2 / 3)
                    a.axvline(e, color=col, ls="--", lw=1.2, label=f"predicted layer edge, {nm} order (2/3 rule)")
            a.axvline(R["A_sx"], color="#00441b", ls="-.", lw=0.9, label="separatrix of the reference")
            a.axvline(e_hh, color="k", ls=":", lw=1.2, label="HH last unlocked regular torus")
            Elab = "1/12" if abs(E - 1 / 12) < 1e-9 else f"{E:g}"
            a.set(xlabel="enclosed section area (HH units)", ylabel=f"rotation number ρ about the {centre}",
                  title=f"HH energy E = {Elab}")
        h_, l_ = ax[0].get_legend_handles_labels()
        fig.legend(h_, l_, loc="outside lower center", ncol=4, fontsize=9)
        what = r"the calibrated $H_\mathrm{ref}$" if CAL else r"$H_\mathrm{ref}$"
        fig.suptitle(r"Resonance chains and layer edge, 1st vs 2nd order about " + what + ", " + lab
                     + r"  (section x = 0, p$_x$ > 0)", fontsize=12)
        fig.savefig(ps.figpath(f"{stem}__{part}{k7}.png"))
        plt.close(fig)


if __name__ == "__main__":
    if "--plot" in sys.argv:
        lines = []
        for E in ENERGIES:
            lines += report(pickle.loads((ROOT / "results" / f"second_order_layer{SUF}_E{E:.4f}.pkl").read_bytes()))
        (ROOT / "results" / f"second_order_layer{SUF}.txt").write_text(chr(10).join(lines) + chr(10))
        print(chr(10).join(lines))
        plot()
    else:
        main()

"""First-order theory about the resonant reference H_ref: chains and the chaotic layer.

H = H_ref + R exactly (member action-angles), with H_ref = Hbar(J) + 2A(J) cos 3theta2
(scripts/resonant_reference.py). The integrability-breaking part of R is the theta1-dependent
sum  R1 = sum_{k1 != 0} h_k(J) e^{i k.theta}  (all h_k real; selection rule k1 + k2 = 0 mod 3).

1. Integrate H_ref's own orbit on each of its tori (libration inside the triple island,
   circulation on the loop side) over one period T. Along it, theta1 = Omega1' t + periodic.
2. Fourier coefficients of R1 in H_ref's torus angles (phi1, phi):
      V_{m,n} = < sum_k2 h_{m,k2}(J(t)) e^{i(k2 theta2(t) + m(theta1(t) - Omega1' t))} e^{-i n 2pi t/T} >_T
   The pair (m, n) is resonant on the torus where m Omega1' + n (2pi/T) = 0.
3. Each resonance p/q in the section rotation number rho(A) is a chain; reduced to the section
   map (time = the section-crossing angle, frequency w_tau), it is a pendulum with
      half-width in enclosed area  dA = 4 sqrt(pi |V| / (w_tau |drho/dA|)).
   (island: rho = nu/Omega1', w_tau = Omega1';  loop side: rho = nu/(Omega1'+nu), w_tau = Omega1'+nu)
4. Near the separatrix rho -> 0 and the chains crowd together; the chaotic layer is where
   neighbouring chains overlap (Chirikov). Its inner edge = predicted last regular torus,
   compared with the largest unlocked regular HH torus on each side.

Writes results/chaotic_layer_E*.npz, results/chaotic_layer.txt, figures/07_resonant_reference_and_layer/chaotic_layer__{loop,island}.png
Usage: python scripts/chaotic_layer.py [--plot] [--k7]   (--k7: outputs *_k7_*)
"""
import pickle
import sys
from fractions import Fraction
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from resonances import U, K1_MAX, K2_MAX  # noqa: E402
from resonant_reference import ResonantReference, ENERGIES, FIT  # noqa: E402
from todahh import plotstyle as ps  # noqa: E402

NT = 4096          # samples per orbit period
Q_MAX = 80

# --k7: member harmonics up to k1 = 7 (results/structural_rows_k7.pkl) everywhere -- in H_ref's
# Hbar_2 and C_03 as well as in the remainder. The default k1 <= 3 misses the largest fast harmonics
# (HH - Toda is quartic and higher, so |h_k1| peaks at k1 = 4).
K7 = "--k7" in sys.argv
SUF = "_k7" if K7 else ""
if K7:
    K1_MAX = 7
    for _mod in list(sys.modules.values()):
        if getattr(_mod, "K1_MAX", None) == 3 and hasattr(_mod, "K2_MAX"):
            _mod.K1_MAX = 7


def load_rows(E):
    """Structural-member rows at layer energy E (k1 <= 7 harmonics in "h" under --k7)."""
    f = "structural_rows_k7.pkl" if K7 else "structural_rows.pkl"
    rows_all = pickle.loads((ROOT / "results" / f).read_bytes())
    rs = sorted([o for o in rows_all if abs(o["E"] - E) < 1e-4 and o["rows"] is not None], key=lambda r: r["E_T"])
    if K7:
        rs = [dict(r, rows=[dict(t, h=t["h7"]) for t in r["rows"]]) for r in rs]
    return rs


class Layer(ResonantReference):
    def __init__(self, rows, E2):
        super().__init__(rows, E2)
        g = self.g
        h = np.array([[t["h"] for t in r["rows"]] for r in rows]).real      # (E, u, k1, k2), all real
        amax = np.abs(h).max((0, 1))
        self.hk = {}
        for m in range(1, K1_MAX + 1):
            for k2 in range(-K2_MAX, K2_MAX + 1):
                if amax[m + K1_MAX, k2 + K2_MAX] > 1e-9:
                    self.hk[(m, k2)] = RectBivariateSpline(g.ET, U, h[:, :, m + K1_MAX, k2 + K2_MAX], kx=3, ky=3)
        self.ufull = np.linspace(-0.97, 0.97, 801)

    def full_line(self, J1):
        """Splines along J1 = const over the whole u range, including d/dJ1 at fixed J2."""
        g, us = self.g, self.ufull
        ET = np.full_like(us, 0.5 * (g.ET[0] + g.ET[-1]))
        for _ in range(40):
            f = g.v("J1", ET, us) - J1
            ET = ET - f / g.v("J1", ET, us, dE=1)
            if np.abs(f).max() < 1e-15:
                break
        # gradient w.r.t. (J1, J2):  [f_E, f_u] @ inv(d(J1,J2)/d(E,u))
        a, b = g.v("J1", ET, us, dE=1), g.v("J1", ET, us, du=1)
        c, d = g.v("J2", ET, us, dE=1), g.v("J2", ET, us, du=1)
        det = a * d - b * c
        d1 = lambda n: (g.v(n, ET, us, dE=1) * d - g.v(n, ET, us, du=1) * c) / det
        L = {n: CubicSpline(us, g.v(n, ET, us)) for n in ("J2", "Hbar", "A")}
        L["Hb1"] = CubicSpline(us, d1("Hbar"))
        L["A1"] = CubicSpline(us, d1("A"))
        L["h"] = {k: CubicSpline(us, s.ev(ET, us)) for k, s in self.hk.items()}
        L["ET"] = ET
        return L

    def orbit(self, J1):
        """One period of H_ref's orbit on the torus (J1, E2). Returns frequencies and V_{m,n}."""
        E = self.E2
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

        c0 = (E - L["Hbar"](0.0)) / (2 * L["A"](0.0))
        if kind == "lib":
            y0 = [0.0, np.arccos(c0) / 3, 0.0]
            ev = lambda t, y: y[0]
            ev.direction = 1
        else:
            ulo = a[2][0]
            y0 = [ulo, 0.0, 0.0]
            ev = lambda t, y: abs(y[1]) - 2 * np.pi
            ev.direction = 1
        ev.terminal = True
        # step off the event surface first (the orbit is periodic, so the start point is arbitrary)
        y0 = solve_ivp(rhs, (0, 1e-2), y0, method="DOP853", rtol=1e-12, atol=1e-14).y[:, -1]
        y0[2] = 0.0
        # one full period is measured from the stepped-off point itself (an event on the original surface
        # would fire 1e-2 early and leak power into harmonics the symmetry forbids)
        if kind == "circ":                         # a 2 pi advance of theta2 from its start
            th20 = y0[1]
            ev = lambda t, y: abs(y[1] - th20) - 2 * np.pi
        else:                                      # return to the start's u, moving the same way (u increasing)
            u0 = y0[0]
            ev = lambda t, y: y[0] - u0
        ev.direction = 1
        t_end, T = 300.0, None
        while T is None and t_end < 1e6:
            s = solve_ivp(rhs, (0, t_end), y0, method="DOP853", rtol=1e-11, atol=1e-13, events=ev, dense_output=True)
            te = s.t_events[0][s.t_events[0] > 1e-3]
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
        for m in range(1, K1_MAX + 1):
            F = sum(L["h"][(mm, k2)](u) * np.exp(1j * k2 * th2) for (mm, k2) in self.hk if mm == m)
            F = F * np.exp(1j * m * dth1)
            V[m] = np.fft.fft(F) / NT              # V[m][n] multiplies e^{+i n nu t}
        if kind == "lib":
            area, wt, rho = 2 * np.pi * a[1], Om1, nu / Om1
        else:
            area, wt, rho = 2 * np.pi * (J1 - a[1]), Om1 + nu, nu / (Om1 + nu)
        return dict(kind=kind, J1=J1, area=area, nu=nu, Om1=Om1, wt=wt, rho=rho, V=V, T=T,
                    dH=np.ptp(L["Hbar"](u) + 2 * L["A"](u) * np.cos(3 * th2)))

    def c0(self, J1):
        L = self.line(J1)
        return (self.E2 - L["Hb"](0.0)) / (2 * L["A"](0.0))

    def tori(self, n_side=70):
        g = self.g
        J1s = np.linspace(g.q["J1"].min(), g.q["J1"].max(), 400)
        c = np.array([self.c0(J) for J in J1s])
        # island centre: c0 = -1; separatrix: c0 = +1 (c0 monotone in J1 on this range)
        i_sx = np.where(np.diff(np.sign(c - 1)))[0][0]
        i_c = np.where(np.diff(np.sign(c + 1)))[0][0]
        Jsx = brentq(lambda J: self.c0(J) - 1, J1s[i_sx], J1s[i_sx + 1], xtol=1e-15)
        Jc = brentq(lambda J: self.c0(J) + 1, J1s[i_c], J1s[i_c + 1], xtol=1e-15)
        sgn = np.sign(Jsx - Jc)                    # direction from centre towards separatrix
        # loop side: from separatrix outwards until the torus leaves the grid
        far = Jsx
        step = abs(Jsx - Jc)
        while self.action(far + sgn * step * 0.05, self.E2) is not None and abs(far - Jsx) < 50 * step:
            far += sgn * step * 0.05
        s = np.concatenate([np.geomspace(1e-7, 1e-2, n_side // 2), np.linspace(1e-2, 1, n_side // 2)[1:]])
        out = {"lib": [], "circ": []}
        for x in s:
            for kind, J in (("lib", Jsx - sgn * x * abs(Jsx - Jc) * 0.999),
                            ("circ", Jsx + sgn * x * abs(far - Jsx) * 0.999)):
                o = self.orbit(J)
                if o is not None and o["kind"] == kind:
                    out[kind].append(o)
        for k in out:
            out[k].sort(key=lambda o: o["area"])
        return out, Jsx


# -------------------------------------------------------------- chains and overlap
def chains(ts, kind, sc):
    """Every first-order chain p/q (p <= 3) on one side. Areas returned in HH units."""
    A = np.array([o["area"] for o in ts]); rho = np.array([o["rho"] for o in ts])
    wt = np.array([o["wt"] for o in ts])
    o = np.argsort(A); A, rho, wt = A[o], rho[o], wt[o]; ts = [ts[i] for i in o]
    # rho is monotone decreasing in A on both sides
    sp_rho = CubicSpline(A, rho)
    drho = sp_rho.derivative()
    out = []
    lo, hi = rho.min(), rho.max()
    for q in range(2, Q_MAX + 1):
        for p in (1, 2, 3):
            if np.gcd(p, q) > 1 or not (lo < p / q < hi):
                continue
            As = brentq(lambda a: sp_rho(a) - p / q, A[0], A[-1])
            best = (0.0, None)
            for j in range(1, K1_MAX + 1):
                m = j * p
                if m > K1_MAX:
                    break
                n = -(j * q) if kind == "lib" else -(j * (q - p))
                if kind == "circ" and (m + n) % 3:   # 3-fold rule (k1 + k2 = 0 mod 3); loop-side tori only
                    continue
                Vs = np.array([abs(t["V"][m][n % NT]) for t in ts])
                v = float(np.interp(As, A, Vs))
                if v > best[0]:
                    best = (v, (m, n))
            w = float(np.interp(As, A, wt))
            if best[1] is None:
                continue
            dA = 4 * np.sqrt(np.pi * best[0] / (w * abs(drho(As))))
            out.append(dict(p=p, q=q, A=As * sc, dA=dA * sc, V=best[0], mn=best[1]))
    out.sort(key=lambda c: c["A"])
    return out, A[-1] * sc


def layer_edge(ch, A_sx, s=1.0):
    """Last regular torus predicted by resonance overlap, counted from the separatrix inward.
    s = 1:   plain Chirikov overlap, all first-order chains.
    s = 2/3: Chirikov's empirical 2/3 rule (overlap tested with widths / s). The rule already
             stands in for the omitted higher-order chains, so it is applied to the primary
             sequence only (chains whose dominant harmonic has m = 1).
    The returned edge is the inner separatrix (A - dA, actual width) of the innermost chain
    connected to the separatrix."""
    use = ch if s == 1.0 else [c for c in ch if c["mn"] and c["mn"][0] == 1]
    reach, edge, bound = A_sx, A_sx, None
    for c in sorted(use, key=lambda c: -c["A"]):
        w = c["dA"] / s
        if c["A"] + w >= reach and c["A"] - w < reach:
            reach, edge, bound = c["A"] - w, c["A"] - c["dA"], c
    return edge, bound


def hh_edge(h, A_cut, jump=0.03):
    """HH last regular (unlocked) torus: end of the contiguous run of unlocked regular orbits
    (orbits locked on a p/q plateau, p <= 3, are chain islands; single orbits more than `jump` above
    the rest are dropped).
    Also returns the plateaus (p, q, min area, max area, count) and the unlocked orbits."""
    h = h[h[:, 2] < A_cut]
    locked = np.zeros(len(h), bool)
    plats = []
    for q in range(2, 40):
        for p in (1, 2, 3):
            if np.gcd(p, q) > 1:
                continue
            s = np.abs(h[:, 1] - p / q) < 2e-5
            if s.sum() >= 2:
                locked |= s
                plats.append((p, q, h[s, 2].min(), h[s, 2].max(), int(s.sum())))
    free = h[~locked]
    a = np.sort(free[:, 2])
    while len(a) > 3 and a[-1] - a[-2] > jump:     # isolated outliers (e.g. barely unlocked chain orbits)
        a = a[:-1]
    return a[-1], plats, free


def hh_chain_gap(free, lo, hi):
    """Full width of a chain in HH: gap in unlocked tori around its locked orbits [lo, hi]."""
    a = free[:, 2]
    below, above = a[a < lo], a[a > hi]
    return (below.max() if len(below) else np.nan), (above.min() if len(above) else np.nan)


def hh_crossing_gap(free, rho):
    """Gap in unlocked HH tori where their rotation number crosses rho (sorted by area).
    Chain orbits locked at p/q can sit at unrelated areas (their polygon area is not a torus area), so the
    crossing of the unlocked rho(A) curve is the reliable place to read a chain's width.
    Note: this area gap is the angle-averaged separatrix width, (2/pi) x the maximum width for a pendulum."""
    f = free[np.argsort(free[:, 2])]
    f = f[np.abs(f[:, 1] - rho) > 3e-4]    # barely unlocked separatrix-layer orbits are not tori outside the chain
    i = np.where(np.diff(np.sign(f[:, 1] - rho)) != 0)[0]
    if not len(i):
        return np.nan, np.nan
    return f[i[0], 2], f[i[0] + 1, 2]


# -------------------------------------------------------------- main
def build(E):
    rs = load_rows(E)
    _, a, kap = FIT[round(E, 5)][:3]
    lay = Layer(rs, E / kap)
    ts, Jsx = lay.tori()
    sc = np.sqrt(kap) / a
    res = dict(E=E, sc=sc)
    for kind in ("lib", "circ"):
        T = ts[kind]
        ch, A_sx = chains(T, kind, sc)
        res[kind] = dict(ch=ch, A_sx=A_sx,
                         area=np.array([o["area"] for o in T]) * sc, rho=np.array([o["rho"] for o in T]),
                         nu=np.array([o["nu"] for o in T]), Om1=np.array([o["Om1"] for o in T]),
                         J1=np.array([o["J1"] for o in T]), dH=np.array([o["dH"] for o in T]),
                         Vmax=np.array([max(abs(o["V"][m][1:NT // 2]).max() for m in range(1, K1_MAX + 1)) for o in T]))
    # validation: orbit frequencies vs the finite-difference ones of resonant_reference
    chk = []
    for kind in ("lib", "circ"):
        for o in ts[kind][len(ts[kind]) // 3::len(ts[kind]) // 3][:2]:
            t = lay.torus(o["J1"])
            if t is not None:
                chk.append((kind, o["nu"], abs(t["nu"]), o["Om1"], t["Om1"]))
    res["check"] = chk
    return res


def main():
    lines = []
    allres = {}
    for E in ENERGIES:
        r = build(E)
        allres[E] = r
        with open(ROOT / "results" / f"chaotic_layer{SUF}_E{E:.4f}.pkl", "wb") as f:
            pickle.dump(r, f)
        lines += report(r)
        print("\n".join(report(r)), flush=True)
    (ROOT / "results" / f"chaotic_layer{SUF}.txt").write_text("\n".join(lines) + "\n")
    plot()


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
                 + ("" if reached else "  [H_ref tori leave the grid before the separatrix: layer not computable]"))
        for s, nm in ((1.0, "overlap"), (2 / 3, "2/3 rule, primary chains")):
            e, b = layer_edge(R["ch"], R["A_sx"], s)
            L.append(f"   predicted last regular torus ({nm}): {e:.4f}  layer {R['A_sx'] - e:.4f}"
                     + (f"  bounded by chain {b['p']}/{b['q']}" if b else ""))
        L.append(f"   HH last unlocked regular torus      : {e_hh:.4f}  gap  {R['A_sx'] - e_hh:.4f}")
        L.append(f"   max |dH| along H_ref orbits {R['dH'].max():.1e}")
        L.append("   chains (dA > 1e-3 or q <= 8):  p/q (m,n)  A_ref  pred. full width | HH locked span, HH gap in unlocked tori")
        pl = {(p, q): (a, b, n) for p, q, a, b, n in plats}
        for c in R["ch"]:
            if not (c["dA"] > 1e-3 or c["q"] <= 8):
                continue
            t = f"   {c['p']}/{c['q']:<3d} {str(c['mn']):9s} {c['A']:.4f}  {2 * c['dA']:.4f}"
            if (c["p"], c["q"]) in pl:
                a, b, n = pl[(c["p"], c["q"])]
                lo, hi = hh_chain_gap(free, a, b)
                t += f"  | {a:.4f}-{b:.4f} (n={n}), gap {lo:.4f}-{hi:.4f} = {hi - lo:.4f}"
            L.append(t)
        rest = [f"{p}/{q} {a:.4f}-{b:.4f}" for p, q, a, b, n in plats
                if not any(c["p"] == p and c["q"] == q and (c["dA"] > 1e-3 or c["q"] <= 8) for c in R["ch"])]
        if rest:
            L.append("   other HH plateaus: " + "; ".join(rest))
    for k, n1, n2, o1, o2 in r["check"]:
        L.append(f"   check {k}: nu orbit {n1:.6f} vs dJ/dE {n2:.6f};  Om1' orbit {o1:.6f} vs {o2:.6f}")
    return L


def report_all():
    lines = []
    for E in ENERGIES:
        lines += report(pickle.loads((ROOT / "results" / f"chaotic_layer{SUF}_E{E:.4f}.pkl").read_bytes()))
    (ROOT / "results" / f"chaotic_layer{SUF}.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


def plot():
    """Two figures, one per side of the triple separatrix: chaotic_layer__loop and chaotic_layer__island."""
    ps.use()
    rs = {E: pickle.loads((ROOT / "results" / f"chaotic_layer{SUF}_E{E:.4f}.pkl").read_bytes()) for E in ENERGIES}
    for kind, code, part, lab, centre in (("circ", 0, "loop", "loop side of the triple separatrix", "loop orbit"),
                                          ("lib", 1, "island", "inside the triple-orbit island", "stable triple orbit")):
        fig, ax = plt.subplots(1, len(ENERGIES), figsize=(5.6 * len(ENERGIES), 5.2), layout="constrained")
        for j, E in enumerate(ENERGIES):
            r = rs[E]
            H = np.load(ROOT / "results" / f"hh_rho_area_E{E:.4f}.npz")["rows"]
            a = ax[j]
            R = r[kind]
            h = H[H[:, 0] == code]
            A_cut = 2 * R["A_sx"] if kind == "lib" else 1.5 * R["A_sx"]
            e_hh, plats, free = hh_edge(h, A_cut)
            hl = h[h[:, 2] < A_cut]
            a.plot(hl[:, 2], hl[:, 1], ".", color="0.35", ms=3, label="HH regular orbits (numerical)")
            o = np.argsort(R["area"])
            a.plot(R["area"][o], R["rho"][o], "-", color="#00441b", lw=1.8, label=r"$H_\mathrm{ref}$ tori (resonant, 2nd order)")
            for c in R["ch"]:
                if c["dA"] < 2e-4:
                    continue
                y = c["p"] / c["q"]
                a.plot([c["A"] - c["dA"], c["A"] + c["dA"]], [y, y], "-", color="C3", lw=2.5, alpha=0.8,
                       solid_capstyle="butt")
            a.plot([], [], "-", color="C3", lw=2.5, label=r"p/q chains about $H_\mathrm{ref}$, 1st order (full width)")
            e1, _ = layer_edge(R["ch"], R["A_sx"], 1.0)
            e23, _ = layer_edge(R["ch"], R["A_sx"], 2 / 3)
            if R["rho"].min() < 0.06:
                a.axvspan(e1, R["A_sx"], color="C3", alpha=0.18, lw=0, label="predicted layer: chains overlap (s = 1)")
                a.axvspan(e23, e1, color="C3", alpha=0.07, lw=0, label="predicted layer: extension by the 2/3 rule")
            a.axvline(R["A_sx"], color="#00441b", ls="--", lw=1, label=r"$H_\mathrm{ref}$ separatrix")
            a.axvline(e_hh, color="k", ls=":", lw=1.2, label="HH last unlocked regular torus")
            Elab = "1/12" if abs(E - 1 / 12) < 1e-9 else f"{E:g}"
            a.set(xlabel="enclosed section area (HH units)", ylabel=f"rotation number ρ about the {centre}",
                  title=f"HH energy E = {Elab}")
        h_, l_ = ax[0].get_legend_handles_labels()
        fig.legend(h_, l_, loc="outside lower center", ncol=4, fontsize=9)
        fig.suptitle(r"Chaotic layer from first-order perturbation theory about $H_\mathrm{ref}$, " + lab
                     + r"  (section x = 0, p$_x$ > 0)", fontsize=12)
        fig.savefig(ps.figpath(f"chaotic_layer__{part}{SUF}.png"))
        plt.close(fig)


if __name__ == "__main__":
    if "--plot" in sys.argv:
        report_all()
        plot()
    else:
        main()

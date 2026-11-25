"""Oscillator (Gustavson) vs Toda perturbation theory: predicted STABILITY
and island structure of HH, against the measured HH values.

Measured (HH, Phase 1 table results/periodic_families_hh.txt):
    residue R(E) of the loop orbit (family 0), the unstable triple orbit
    (family 1) and the stable triple orbit (family 2);
    triple-island edges along y = 0 and the X point (results/islands_compare.txt).

Oscillator theory, order N (Birkhoff-Gustavson normal form K_N):
    the periodic orbits of the integrable normal-form Hamiltonian K_N and the
    residues of their section maps (computed numerically in normal-form
    coordinates; residues are coordinate invariant);
    island edges and X point from the level sets of Gustavson's integral G_N
    on the true HH section (G_N is in the original coordinates).

Toda theory, first order (Phase 3 resonance data, K = (0, 3)):
    pendulum H = G p^2/2 + 2|h| cos phi about the resonant torus.
    libration frequency nu = sqrt(2 G |h|); the section map advances the
    pendulum by one fast period 2 pi / Omega_bar_1, so
      stable triple:   rho = nu / Omega_bar_1,  R = sin^2(pi rho)
      unstable triple: sigma = nu,              R = -sinh^2(pi nu / Omega_bar_1)
      loop orbit:      rho from the Toda + dh0/dJ frequencies (Phase 3);
    island edges: Phase 3 full pendulum with phase (results/islands_phase.txt).

Usage
  python scripts/stability_compare.py [nproc]   # compute (multiprocessing pool; slow) + plot
  python scripts/stability_compare.py --plot    # re-plot from saved results (seconds)

Writes results/stability_compare.txt, results/stability_toda_pendulum.txt,
figures/stability_compare.png
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from todahh.gustavson import normal_form, hh_hamiltonian, gustavson_integral, PolyEval, lie_exp  # noqa: E402
from todahh.potentials import phi_hh  # noqa: E402
from todahh import plotstyle as ps  # noqa: E402
from resonances import ENERGIES as RES_E  # noqa: E402

ORDERS = [4, 6, 8, 10]
E_GRID = np.round(np.arange(0.02, 0.1661, 0.0075), 4)
S2 = 1 / np.sqrt(2)


# ------------------------------------------------------------ polynomial calculus
def dpoly(p, j):
    """d/d(variable j) of a (z1, z2, w1, w2) polynomial dict."""
    out = {}
    for m, c in p.items():
        if m[j]:
            mm = list(m); mm[j] -= 1
            out[tuple(mm)] = out.get(tuple(mm), 0) + c * m[j]
    return out or {(0, 0, 0, 0): 0.0}


def _ceval(p, w):
    x, y, px, py = w
    v = [S2 * (x - 1j * px), S2 * (y - 1j * py), S2 * (x + 1j * px), S2 * (y + 1j * py)]
    return sum(c * v[0] ** m[0] * v[1] ** m[1] * v[2] ** m[2] * v[3] ** m[3] for m, c in p.items())


class NormalForm:
    """K_N as a real Hamiltonian in normal-form coordinates (x, y, px, py)."""

    def __init__(self, N):
        K, _ = normal_form(hh_hamiltonian(), N)
        self.K = PolyEval(K)
        ds = [dpoly(K, j) for j in range(4)]
        mons = sorted(set().union(*[d.keys() for d in ds]))
        self.M = np.array(mons, int)
        self.C = np.array([[d.get(m, 0) for d in ds] for m in mons], complex)
        self.pmax = self.M.max() + 1
        # normal-form coordinates as functions of the original ones:
        # zeta_j = exp(-L_W3) ... exp(-L_WN) z_j   (so that G = H2(zeta))
        _, Ws = normal_form(hh_hamiltonian(), N)
        self.coord = []
        for j in range(4):
            e = [0, 0, 0, 0]; e[j] = 1
            f = {tuple(e): 1.0 + 0j}
            for W in reversed(Ws):
                if W:
                    f = lie_exp(f, W, N - 1, sign=-1.0)
            self.coord.append(f)

    def to_normal(self, w):
        z1, z2, w1, w2 = [_ceval(f, w) for f in self.coord]
        return np.array([S2 * (z1 + w1), S2 * (z2 + w2), 1j * S2 * (z1 - w1), 1j * S2 * (z2 - w2)]).real

    def seed_from_hh(self, w_hh, E):
        """HH phase-space point -> normal-form coords -> flow of K to the
        section x = 0 (p_x > 0) -> (y, p_y) seed on the normal-form section."""
        w = self.to_normal(w_hh)
        ev = lambda t, w: w[0]
        ev.direction = 1; ev.terminal = True
        s = solve_ivp(self.rhs, (0, 30), w, events=ev, rtol=1e-10, atol=1e-12, method="DOP853")
        if not len(s.t_events[0]):
            return None
        q = s.y_events[0][0]
        return np.array([q[1], q[3]])

    def _cd(self, w):
        x, y, px, py = w
        v = np.array([S2 * (x - 1j * px), S2 * (y - 1j * py), S2 * (x + 1j * px), S2 * (y + 1j * py)])
        pw = v[:, None] ** np.arange(self.pmax)[None, :]          # (4, pmax)
        vals = pw[0, self.M[:, 0]] * pw[1, self.M[:, 1]] * pw[2, self.M[:, 2]] * pw[3, self.M[:, 3]]
        return vals @ self.C

    def rhs(self, _, w):
        dz1, dz2, dw1, dw2 = self._cd(w)
        dKdq = [S2 * (dz1 + dw1), S2 * (dz2 + dw2)]
        dKdp = [S2 * (-1j * dz1 + 1j * dw1), S2 * (-1j * dz2 + 1j * dw2)]
        return [dKdp[0].real, dKdp[1].real, -dKdq[0].real, -dKdq[1].real]

    def energy(self, w):
        return float(self.K(np.asarray(w, float)))

    def on_section(self, E, y, py):
        """(0, y, px, py) with px > 0 and K = E (smallest such px)."""
        f = lambda px: self.energy([0.0, y, px, py]) - E
        ps = np.linspace(1e-6, 1.5, 300)
        v = np.array([f(p) for p in ps])
        k = np.nonzero(np.sign(v[1:]) != np.sign(v[:-1]))[0]
        if not len(k):
            return None
        return np.array([0.0, y, brentq(f, ps[k[0]], ps[k[0] + 1], xtol=1e-14), py])

    def ret(self, E, yp):
        w0 = self.on_section(E, *yp)
        if w0 is None:
            return None, None
        ev = lambda t, w: w[0]
        ev.direction = 1; ev.terminal = True
        # start just after the section so the t=0 root is not reported
        s0 = solve_ivp(self.rhs, (0, 0.5), w0, rtol=1e-11, atol=1e-12, method="DOP853")
        s = solve_ivp(self.rhs, (0.5, 60), s0.y[:, -1], events=ev, rtol=1e-11, atol=1e-12,
                      method="DOP853")
        if not len(s.t_events[0]):
            return None, None
        w = s.y_events[0][0]
        return np.array([w[1], w[3]]), s.t_events[0][0]

    def fixed_point(self, E, seed, h=1e-6):
        x = np.array(seed, float)
        for _ in range(25):
            f0, T = self.ret(E, x)
            if f0 is None:
                return None
            r = f0 - x
            Jm = np.zeros((2, 2))
            for j in range(2):
                d = np.zeros(2); d[j] = h
                fp, _ = self.ret(E, x + d); fm, _ = self.ret(E, x - d)
                if fp is None or fm is None:
                    return None
                Jm[:, j] = (fp - fm) / (2 * h)
            if np.linalg.norm(r) < 1e-10:
                return dict(yp=x, T=T, R=(2 - np.trace(Jm)) / 4) if T > 3 else None
            x = x - np.linalg.solve(Jm - np.eye(2), r)
        return None

    def find_orbit(self, E, seed, line, half=0.08, n=33, accept=lambda po: True):
        """Scan the symmetry line ('y': p_y = 0; 'p': y = 0) around the HH seed for
        near-fixed points of the return map, then Newton from the best ones."""
        s = np.linspace(-half, half, n)
        pts = [(seed[0] + d, 0.0) if line == "y" else (0.0, seed[1] + d) for d in s]
        res = []
        for q in pts:
            f, T = self.ret(E, q)
            res.append(np.inf if f is None or T < 3 else np.linalg.norm(f - np.array(q)))
        res = np.array(res)
        cand = [i for i in range(n) if np.isfinite(res[i]) and
                res[i] <= res[max(i - 1, 0)] and res[i] <= res[min(i + 1, n - 1)]]
        cand.sort(key=lambda i: abs(s[i]))
        for i in cand[:3]:
            po = self.fixed_point(E, pts[i])
            if po is not None and accept(po):
                return po
        return None


# ------------------------------------------------------------ measured HH
def hh_families():
    tab = np.loadtxt(ROOT / "results" / "periodic_families_hh.txt")
    return {f: tab[tab[:, 0] == f] for f in (0, 1, 2)}


# ------------------------------------------------------------ Gustavson section geometry
def g_on_line(Gp, E, pys, y=0.0):
    ke = 2 * (E - phi_hh(0.0, y)) - pys ** 2
    W = np.stack([np.zeros_like(pys), np.full_like(pys, y), np.sqrt(np.maximum(ke, 0)), pys], -1)
    return Gp(W)


def g_island(Gp, E, yX_seed):
    """X point = critical point of G along p_y = 0 near yX_seed (y < 0); island
    edges on y = 0 = where G crosses G(X) either side of the extremum near p_c."""
    def G2(y, py):
        ke = 2 * (E - phi_hh(0.0, y)) - py ** 2
        return Gp(np.stack([np.zeros_like(y), y, np.sqrt(np.maximum(ke, 0)), py], -1))
    ys = np.linspace(yX_seed * 2.0, 0.0, 800)
    g = G2(ys, 0 * ys)
    dg = np.gradient(g, ys)
    k = np.nonzero(np.sign(dg[1:]) != np.sign(dg[:-1]))[0]
    h = 1e-3
    sad = [i for i in k if np.gradient(dg, ys)[i] *
           (G2(ys[i:i + 1], np.array([h])) + G2(ys[i:i + 1], np.array([-h])) - 2 * g[i])[0] < 0]
    if not sad:
        return np.nan, np.nan, np.nan
    i = min(sad, key=lambda i: abs(ys[i] - yX_seed))
    yX, gX = ys[i], g[i]
    pc = np.sqrt(2 * E) / 2
    pys = np.linspace(0.05 * pc, 0.999 * np.sqrt(2 * E), 3000)
    gl = g_on_line(Gp, E, pys)
    j0 = np.argmin(abs(pys - pc))
    # centre = extremum of G on the line near p_c
    seg = slice(max(j0 - 400, 0), min(j0 + 400, len(pys)))
    jc = seg.start + (np.argmax(gl[seg]) if gl[j0] > gX else np.argmin(gl[seg]))
    s = np.sign(gl - gX)
    lo = hi = np.nan
    for j in range(jc, 0, -1):
        if s[j - 1] != s[jc]:
            lo = pys[j]; break
    for j in range(jc, len(pys) - 1):
        if s[j + 1] != s[jc]:
            hi = pys[j]; break
    return yX, lo, hi


# ------------------------------------------------------------ Toda pendulum predictions
def toda_predictions():
    out = []
    for E in RES_E:
        d = np.load(ROOT / "results" / f"resonances_E{E:.5f}.npz")
        i = np.nonzero((d["res_k"] == [0, 3]).all(1))[0][0]
        h, G = float(d["res_hK"][i]), float(d["res_G"][i])
        # Omega_bar_1 at the resonant torus (u = res_u)
        Om1 = np.interp(float(d["res_u"][i]), d["us"], d["Ob"][:, 0])
        nu = np.sqrt(2 * abs(G) * h)
        rho = nu / Om1
        out.append((E, np.sin(np.pi * rho) ** 2, -np.sinh(np.pi * rho) ** 2, 2 * np.pi / Om1, rho))
    return np.array(out)


_NF = {}


def one(args):
    N, E = args
    if N not in _NF:
        _NF[N] = (NormalForm(N), PolyEval(gustavson_integral(N)))
    nf, Gp = _NF[N]
    fam = hh_families()
    res = []
    for f in (0, 1, 2):
        y0, p0 = np.interp(E, fam[f][:, 1], fam[f][:, 2]), np.interp(E, fam[f][:, 1], fam[f][:, 3])
        w_hh = np.array([0.0, y0, np.sqrt(max(2 * (E - phi_hh(0.0, y0)) - p0 ** 2, 0)), p0])
        seed = nf.seed_from_hh(w_hh, E)
        ok = (lambda po: po["R"] < 0) if f == 1 else (lambda po: po["R"] > 0)
        po = nf.fixed_point(E, seed) if seed is not None else None
        if po is None or not ok(po):
            po = nf.find_orbit(E, seed if seed is not None else (y0, p0), "y" if abs(p0) < 1e-9 else "p",
                               half=0.04, n=17, accept=ok)
        res += [po["R"], po["T"]] if po else [np.nan, np.nan]
    yX, lo, hi = g_island(Gp, E, np.interp(E, fam[1][:, 1], fam[1][:, 2]))
    print(f"N={N} E={E:.4f} R_loop={res[0]:.4f} R_unst={res[2]:.4f} R_stab={res[4]:.4f} "
          f"T_stab={res[5]:.3f} yX={yX:.4f} island=[{lo:.4f},{hi:.4f}]", flush=True)
    return (N, E, *res, yX, lo, hi)


def main():
    from multiprocessing import Pool
    fam = hh_families()
    if "--plot" not in sys.argv:
        with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 6) as pool:
            rows = pool.map(one, [(N, E) for N in ORDERS for E in E_GRID], chunksize=1)
        R = np.array(rows)
    else:
        R = np.loadtxt(ROOT / "results" / "stability_compare.txt")
        TP = toda_predictions()
        return plot(R, TP, fam)
    np.savetxt(ROOT / "results" / "stability_compare.txt", R, fmt="%.6g",
               header="N E R_loop T_loop R_unstable_triple T_unst R_stable_triple T_stab yX G_island_in G_island_out")
    TP = toda_predictions()
    np.savetxt(ROOT / "results" / "stability_toda_pendulum.txt", TP, fmt="%.6g",
               header="E R_stable_triple R_unstable_triple T_pred rho_lib")
    plot(R, TP, fam)


# oscillator orders: one blue ramp (darker = higher order) + a distinct dash pattern each
_OSC_LS = {4: (0, (1, 1.5)), 6: (0, (5, 2)), 8: (0, (6, 2, 1.5, 2)), 10: (0, (10, 2.5))}
OSC = lambda N: dict(color=plt.cm.Blues(0.4 + 0.55 * (N - 4) / 6), ls=_OSC_LS[N], lw=1.8)
TODA = dict(color="#b2182b", ls="-", marker="^", lw=2.2, ms=6)
HH = dict(color="k", ls="-", lw=2.4)


def _shade_residue(a, lo, hi):
    """Grey bands where a periodic orbit is unstable: R < 0 (hyperbolic) and
    R > 1 (inverse hyperbolic); 0 < R < 1 is stable (elliptic)."""
    a.axhspan(lo, 0, color="0.88", zorder=0)
    if hi > 1:
        a.axhspan(1, hi, color="0.88", zorder=0)
    a.set_ylim(lo, hi)


def plot(R, TP, fam):
    ps.use()
    meas = np.loadtxt(ROOT / "results" / "islands_compare.txt")
    ph = np.loadtxt(ROOT / "results" / "islands_phase.txt")
    loop = np.loadtxt(ROOT / "results" / "loop_rotation.txt")
    fig, ax = plt.subplots(2, 3, figsize=(16, 10.4))
    rlab = "residue R = (2 − Tr M)/4"
    # ---- residues (row 0): loop, stable triple, unstable triple
    titles = {0: "(a) loop orbit: residue",
              2: "(b) stable triple orbit (island centre): residue",
              1: "(c) unstable triple orbit (X point): residue"}
    for c, f in enumerate((0, 2, 1)):
        a = ax[0, c]
        a.plot(fam[f][:, 1], fam[f][:, 5], **HH)
        for N in ORDERS:
            s = R[R[:, 0] == N]
            a.plot(s[:, 1], s[:, 2 + 2 * f], **OSC(N))
        if f == 0:
            a.plot(loop[:, 0], np.sin(np.pi * loop[:, 3]) ** 2, **TODA)
            _shade_residue(a, -0.1, 1.3)
            a.text(0.03, 0.97, "Toda: R = sin²(πρ), ρ from the Toda + ∂h₀/∂J\nfrequencies "
                   "(N=4 ≈ N=6 and N=8 ≈ N=10: curves overlap)", transform=a.transAxes, va="top", fontsize=8)
        elif f == 2:
            a.plot(TP[:, 0], TP[:, 1], **TODA)
            _shade_residue(a, -0.1, 1.6)
            a.text(0.03, 0.97, "Toda: pendulum, R = sin²(πν/Ω̄₁), ν = √(2G|h|)\n"
                   "N=4: R ≡ 0 (triple orbits not isolated;\nonly sporadic points converge)",
                   transform=a.transAxes, va="top", fontsize=8)
        else:
            a.plot(TP[:, 0], TP[:, 2], **TODA)
            a.set_yscale("symlog", linthresh=0.01)
            a.axhspan(-3, 0, color="0.88", zorder=0)
            a.set_ylim(-2, 0.004)
            a.text(0.97, 0.97, "Toda: pendulum, R = −sinh²(πν/Ω̄₁)\nN=4: R ≡ 0 (degenerate)\n"
                   "axis: linear for |R| < 0.01, log beyond", transform=a.transAxes, va="top",
                   ha="right", fontsize=8)
        if f != 1:
            a.text(0.03, 0.6, "grey: unstable (R < 0 or R > 1)\nwhite: stable (0 < R < 1)",
                   transform=a.transAxes, va="bottom", fontsize=8, color="0.3")
        else:
            a.text(0.03, 0.03, "grey: R < 0, unstable (hyperbolic)\nmore negative = more unstable",
                   transform=a.transAxes, va="bottom", fontsize=8, color="0.3")
        a.set(xlabel="energy E", ylabel=rlab, title=titles[f])
    # ---- island width
    a = ax[1, 0]
    a.plot(meas[:, 0], meas[:, 3] - meas[:, 2], marker="o", ms=6, **HH)
    for N in ORDERS:
        s = R[R[:, 0] == N]
        a.plot(s[:, 1], s[:, 10] - s[:, 9], **OSC(N))
    a.plot(ph[:, 0], ph[:, 6] - ph[:, 5], **TODA)
    a.annotate("HH island breaking up\n(stable triple unstable\nfrom E ≈ 0.135)", (meas[-1, 0], meas[-1, 3] - meas[-1, 2]),
               (0.105, 0.04), fontsize=8, arrowprops=dict(arrowstyle="->", color="0.4"))
    a.text(0.03, 0.97, "oscillator: island edges from level sets of G_N\n"
           "Toda: pendulum separatrix (using the phase of h_(0,3))\n"
           "N=4: no island; N=6: edges found only for E ≤ 0.095",
           transform=a.transAxes, va="top", fontsize=8)
    a.set(xlabel="energy E", ylabel="island width along the line y = 0  (Δp_y)",
          title="(d) width of the triple-orbit island")
    # ---- X point
    a = ax[1, 1]
    a.plot(meas[:, 0], meas[:, 6], marker="o", ms=6, **HH)
    for N in ORDERS:
        s = R[R[:, 0] == N]
        a.plot(s[:, 1], s[:, 8], **OSC(N))
    a.plot(meas[:, 0], meas[:, 7], **TODA)
    a.text(0.97, 0.97, "oscillator: saddle of G_N on p_y = 0\n"
           "Toda: point of the resonant torus I = 0\n(zeroth order)", transform=a.transAxes,
           va="top", ha="right", fontsize=8)
    a.set(xlabel="energy E", ylabel="y of the X point on the line p_y = 0",
          title="(e) position of the X point (unstable triple orbit)")
    # ---- stable triple period
    a = ax[1, 2]
    a.plot(fam[2][:, 1], fam[2][:, 4], **HH)
    for N in ORDERS:
        s = R[R[:, 0] == N]
        a.plot(s[:, 1], s[:, 7], **OSC(N))
    a.plot(TP[:, 0], TP[:, 3], **TODA)
    a.text(0.03, 0.97, "Toda: one fast period 2π/Ω̄₁ of the resonant torus", transform=a.transAxes,
           va="top", fontsize=8)
    a.set(xlabel="energy E", ylabel="period T of the stable triple orbit",
          title="(f) period of the stable triple orbit")
    from matplotlib.lines import Line2D
    hand = [Line2D([], [], **HH, label="HH, measured (Newton-converged periodic orbits / separatrix)")] + \
           [Line2D([], [], **OSC(N), label=f"oscillator normal form, order N={N}") for N in ORDERS] + \
           [Line2D([], [], **TODA, label="Toda first order (pendulum about the (0,3) resonance; "
                   "panel (a): Toda + ∂h₀/∂J)")]
    fig.legend(handles=hand, loc="lower center", ncol=3, frameon=False, fontsize=9)
    fig.suptitle("Which perturbation theory predicts HH's periodic orbits, their stability and the "
                 "triple-orbit island better:\noscillator (Birkhoff–Gustavson normal form, order N) or "
                 "Toda first order?", fontsize=12)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    fig.savefig(ROOT / "figures" / "stability_compare.png", dpi=110)
    plt.close(fig)


if __name__ == "__main__":
    main()

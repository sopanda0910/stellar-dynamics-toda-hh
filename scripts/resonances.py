"""Phase 3 (toda.pdf, 'After checks pass'): resonances of HH treated as a
perturbation of Toda, and the pendulum prediction of each trapped island.

First-order (averaged) Hamiltonian:  Hbar(J) = H_T(J) + h_0(J), with
h_k(J) the Fourier coefficients of Delta = Phi_HH - Phi_Toda on the Toda torus.
An HH orbit of energy E sits near the torus with Hbar(J) = E, i.e. at Toda
energy E_T = E - h_0. Frequencies: Omega (Toda) and Omegabar = Omega + dh_0/dJ.

For each E we build Toda tori on a grid (E_T rows x u = I / I_max(E_T)),
spline every quantity, and on the curve Hbar = E evaluate
  * k.Omega and k.Omegabar vs I for small k          (the note's plot)
  * resonances K: K.Omegabar = 0; slow frequency K.Omegabar
  * G = K . (dOmegabar/dJ) . K   (the note's dOmega_slow/dJ_slow)
  * pendulum  H = G p^2/2 + 2|h_K| cos(K.theta + arg h_K)
    -> island half-width  dp = 2 sqrt(2|h_K| / |G|),  dJ = K dp.
The Hessian dOmegabar/dJ must be symmetric: a built-in check.

Basis: fast/slow, continued from the cw loop end (u = +1) exactly as in
scripts/toda_J_table.py, so J here and in the table agree.

Writes results/resonances_E<E>.npz, figures/03_first_order_toda/resonances_kOmega__{pendulum,zeros}.png

Usage: python scripts/resonances.py              (analyse cached tori, save npz, plot; ~1 min)
       python scripts/resonances.py --plot       (same, but do not rewrite the npz files)
       python scripts/resonances.py --recompute  (rebuild all tori: 36 rows x 41 tori, 12 processes)
"""
import sys
from multiprocessing import Pool
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import brentq, minimize_scalar

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh.potentials import phi_toda, henon_integral  # noqa: E402
from todahh.toda_torus import TodaTorus, section_point  # noqa: E402
from todahh import plotstyle as ps  # noqa: E402

ENERGIES = [0.03, 0.05, 1 / 12, 0.105, 0.125, 0.145]
U = np.linspace(-0.97, 0.97, 41)
N_FFT = 64
K1_MAX, K2_MAX = 3, 30

# --k7 (any script that imports this module): fast harmonics k1 <= 7 everywhere. Delta is quartic and higher, so
# |h_k1| peaks at k1 = 4; with k1 <= 3 the second-order average misses an eps^2 term on the loop side
# (docs/sections/method_checks.md section 6). Rows come from the *_k7.pkl files built by scripts/rows_k7.py
# (same tori, "h" replaced by the k1 <= 7 array "h7"); outputs of the scripts that honour it get SUF7 = "_k7".
K7 = "--k7" in sys.argv
SUF7 = "_k7" if K7 else ""
if K7:
    K1_MAX = 7
K7_FILES = {"structural_rows.pkl": "structural_rows_k7.pkl", "dense_rows.pkl": "dense_rows_k7.pkl",
            "resonance_rows.pkl": "resonance_rows_k7.pkl"}


def load_rows_file(name):
    """Torus rows from results/<name>; under --k7 the k1 <= 7 version with h = h7."""
    import pickle
    if not K7:
        return pickle.loads((ROOT / "results" / name).read_bytes())
    rows = pickle.loads((ROOT / "results" / K7_FILES[name]).read_bytes())
    return [dict(r, rows=None if r["rows"] is None else [dict(t, h=t["h7"]) for t in r["rows"]]) for r in rows]


def rows_for(E):
    """Toda energies E_T covering E - h_0 (h_0 < 0, |h_0| grows ~ E^2)."""
    span = max(0.004, 0.9 * E ** 2)
    return E + np.linspace(-0.1 * span, 1.0 * span, 6)


def line_I(E, y):
    return float(henon_integral(section_point(E, y, 0.0)))


def loop_centres(E):
    f = lambda y: phi_toda(0.0, y) - E
    y0, y1 = brentq(f, -3, 0), brentq(f, 0, 3)
    a = minimize_scalar(lambda y: line_I(E, y), bounds=(y0 * 0.999, 0), method="bounded",
                        options={"xatol": 1e-12})
    b = minimize_scalar(lambda y: -line_I(E, y), bounds=(0, y1 * 0.999), method="bounded",
                        options={"xatol": 1e-12})
    return a.x, b.x, -b.fun   # y of ccw centre, y of cw centre, I_max


def row(args):
    """All tori of one E_T row, continued in u from the cw-loop end."""
    E_T, = args
    ya, yb, Imax = loop_centres(E_T)
    out = []
    prev = None
    for u0 in U[::-1]:
        # a rare torus defeats the lattice search: nudge u slightly and retry
        for u in (u0, u0 + 2e-3, u0 - 2e-3, u0 + 5e-3):
            try:
                y = brentq(lambda yy: line_I(E_T, yy) - u * Imax, ya, yb, xtol=1e-14)
                T = TodaTorus(section_point(E_T, y, 0.0), ref=prev)
                break
            except (RuntimeError, np.linalg.LinAlgError, ValueError):
                continue
        else:
            raise RuntimeError(f"no torus near u={u0} at E_T={E_T}")
        prev = T
        c, k, _ = T.fourier(n=N_FFT)
        k1 = np.arange(-K1_MAX, K1_MAX + 1)
        k2 = np.arange(-K2_MAX, K2_MAX + 1)
        h = c[np.ix_(k1 % N_FFT, k2 % N_FFT)]
        out.append(dict(u=u, I=T.I, J=T.J, Om=T.Omega, OmI=T.OmegaI, h=h))
    out = out[::-1]
    return dict(E_T=E_T, Imax=Imax, rows=out)


class Grid:
    """Splines of torus quantities over (E_T, u)."""

    def __init__(self, rows):
        self.ET = np.array([r["E_T"] for r in rows])
        self.Imax = np.array([r["Imax"] for r in rows])
        get = lambda f: np.array([[f(t) for t in r["rows"]] for r in rows])
        self.q = {
            "J1": get(lambda t: t["J"][0]), "J2": get(lambda t: t["J"][1]),
            "Om1": get(lambda t: t["Om"][0]), "Om2": get(lambda t: t["Om"][1]),
            "OmI1": get(lambda t: t["OmI"][0]), "OmI2": get(lambda t: t["OmI"][1]),
            "h0": get(lambda t: t["h"][K1_MAX, K2_MAX].real),
        }
        self.habs = np.abs(np.array([[t["h"] for t in r["rows"]] for r in rows]))  # (rows, u, k1, k2)
        self.sp = {n: RectBivariateSpline(self.ET, U, v, kx=3, ky=3) for n, v in self.q.items()}
        self.spImax = np.polyfit(self.ET, self.Imax, 3)
        # Omegabar on the nodes, then splined as well
        E2, U2 = np.meshgrid(self.ET, U, indexing="ij")
        ob = self._omegabar(E2.ravel(), U2.ravel())
        self.sp["Ob1"] = RectBivariateSpline(self.ET, U, ob[:, 0].reshape(E2.shape), kx=3, ky=3)
        self.sp["Ob2"] = RectBivariateSpline(self.ET, U, ob[:, 1].reshape(E2.shape), kx=3, ky=3)

    def v(self, name, ET, u, dE=0, du=0):
        return self.sp[name].ev(ET, u, dx=dE, dy=du)

    def imax(self, ET, d=0):
        return np.polyval(np.polyder(self.spImax, d) if d else self.spImax, ET)

    def d_EI(self, name, ET, u):
        """(df/dE at fixed I, df/dI at fixed E) from the (E_T, u) spline."""
        Im, dIm = self.imax(ET), self.imax(ET, 1)
        fu = self.v(name, ET, u, du=1)
        fE = self.v(name, ET, u, dE=1)
        return fE - fu * u * dIm / Im, fu / Im

    def B(self, ET, u):
        """d(E, I)/dJ: rows (Omega; Omega^I)."""
        return np.array([[self.v("Om1", ET, u), self.v("Om2", ET, u)],
                         [self.v("OmI1", ET, u), self.v("OmI2", ET, u)]])

    def _omegabar(self, ETs, us):
        out = []
        for ET, u in zip(ETs, us):
            g = np.array(self.d_EI("h0", ET, u))
            out.append(np.array([self.v("Om1", ET, u), self.v("Om2", ET, u)]) + g @ self.B(ET, u))
        return np.array(out)

    def hessian(self, ET, u):
        """dOmegabar_i / dJ_j  (should be symmetric)."""
        D = np.array([self.d_EI("Ob1", ET, u), self.d_EI("Ob2", ET, u)])   # rows i, cols (E, I)
        return D @ self.B(ET, u)

    def hk(self, ET, u, k):
        """|h_k| interpolated (bilinear in the node table)."""
        i = np.clip(np.searchsorted(self.ET, ET) - 1, 0, len(self.ET) - 2)
        j = np.clip(np.searchsorted(U, u) - 1, 0, len(U) - 2)
        a = (ET - self.ET[i]) / (self.ET[i + 1] - self.ET[i])
        b = (u - U[j]) / (U[j + 1] - U[j])
        H = self.habs[:, :, k[0] + K1_MAX, k[1] + K2_MAX]
        return ((1 - a) * (1 - b) * H[i, j] + a * (1 - b) * H[i + 1, j]
                + (1 - a) * b * H[i, j + 1] + a * b * H[i + 1, j + 1])


def on_energy_curve(g, E, us):
    """E_T(u) with Hbar = E_T + h_0(E_T, u) = E."""
    out = []
    for u in us:
        f = lambda ET: ET + g.v("h0", ET, u) - E
        out.append(brentq(f, g.ET[0], g.ET[-1], xtol=1e-14))
    return np.array(out)


def analyse(E, rows):
    g = Grid(rows)
    us = np.linspace(-0.97, 0.97, 801)
    ET = on_energy_curve(g, E, us)
    I = us * g.imax(ET)
    Om = np.column_stack([g.v("Om1", ET, us), g.v("Om2", ET, us)])
    Ob = np.column_stack([g.v("Ob1", ET, us), g.v("Ob2", ET, us)])
    J = np.column_stack([g.v("J1", ET, us), g.v("J2", ET, us)])
    asym = []
    res = []
    for k1 in range(0, K1_MAX + 1):
        for k2 in range(-K2_MAX, K2_MAX + 1):
            if (k1, k2) == (0, 0) or (k1 == 0 and k2 <= 0):
                continue
            s = Ob @ np.array([k1, k2])
            for i in np.nonzero(np.sign(s[:-1]) != np.sign(s[1:]))[0]:
                f = (s[i]) / (s[i] - s[i + 1])
                u_r = us[i] + f * (us[i + 1] - us[i])
                ET_r = on_energy_curve(g, E, [u_r])[0]
                hK = g.hk(ET_r, u_r, (k1, k2))
                if hK < 1e-9:
                    continue
                M = g.hessian(ET_r, u_r)
                asym.append(abs(M[0, 1] - M[1, 0]) / np.abs(M).max())
                K = np.array([k1, k2])
                G = K @ M @ K
                dp = 2 * np.sqrt(2 * hK / abs(G))
                Jr = np.array([g.v("J1", ET_r, u_r), g.v("J2", ET_r, u_r)])
                res.append(dict(k=(k1, k2), u=u_r, I=u_r * g.imax(ET_r), E_T=ET_r, hK=hK, G=G, dp=dp,
                                J=Jr, dJ=K * dp, Om=[g.v("Ob1", ET_r, u_r), g.v("Ob2", ET_r, u_r)]))
    # the same zeros using the bare Toda frequencies (the note's k.Omega)
    bare = []
    for r in res:
        s = Om @ np.array(r["k"])
        z = np.nonzero(np.sign(s[:-1]) != np.sign(s[1:]))[0]
        bare.append([float(I[i]) for i in z])
    return dict(E=E, us=us, ET=ET, I=I, Om=Om, Ob=Ob, J=J, res=res, bare=bare,
                hess_asym=max(asym) if asym else np.nan, grid=g)


def main():
    import pickle
    cache = ROOT / "results" / "resonance_rows.pkl"
    tasks = [(ET,) for E in ENERGIES for ET in rows_for(E)]
    if cache.exists() and "--recompute" not in sys.argv:
        out = pickle.loads(cache.read_bytes())
    else:
        with Pool(12) as pool:
            out = pool.map(row, tasks, chunksize=1)
        cache.write_bytes(pickle.dumps(out))
    results = []
    for E in ENERGIES:
        rows = [o for o in out if any(abs(o["E_T"] - x) < 1e-12 for x in rows_for(E))]
        rows.sort(key=lambda r: r["E_T"])
        a = analyse(E, rows)
        results.append(a)
        print(f"\nE={E:.4f}: Hessian asymmetry {a['hess_asym']:.1e}; h_0 shifts Omega_slow by "
              f"{np.median(np.abs(a['Ob'][:, 1] - a['Om'][:, 1])):.4f} (median)")
        for r, b in zip(sorted(a["res"], key=lambda r: -r["hK"]), a["bare"]):
            print(f"  K={r['k']}: I_r={r['I']:+.4f} |h_K|={r['hK']:.2e} G={r['G']:+.3e} "
                  f"half-width dp={r['dp']:.2e}  dJ={np.round(r['dJ'], 5)}")
        if "--plot" in sys.argv:
            continue
        np.savez(ROOT / "results" / f"resonances_E{E:.5f}.npz",
                 E=E, us=a["us"], ET=a["ET"], I=a["I"], Om=a["Om"], Ob=a["Ob"], J=a["J"],
                 res_k=np.array([r["k"] for r in a["res"]]), res_I=np.array([r["I"] for r in a["res"]]),
                 res_u=np.array([r["u"] for r in a["res"]]), res_ET=np.array([r["E_T"] for r in a["res"]]),
                 res_hK=np.array([r["hK"] for r in a["res"]]), res_G=np.array([r["G"] for r in a["res"]]),
                 res_dp=np.array([r["dp"] for r in a["res"]]), res_J=np.array([r["J"] for r in a["res"]]))
    plot(results)


def _canonical_k(k):
    """Merge each resonance with its mirror image: the reflection that swaps
    the two loop orbits (u -> -u) maps (k1, k2) -> (k1, k1 - k2) in this basis,
    e.g. (1, 5) <-> (1, -4). Both have the same |h_K|, G and width."""
    k1, k2 = int(k[0]), int(k[1])
    return (k1, k2) if (k1 == 0 or k2 < 0) else (k1, k1 - k2)


RES_STYLE = {(0, 3): ("o", "C0"), (0, 6): ("s", "C2"), (1, -4): ("^", "C3"), (1, -7): ("v", "C1")}


def _res_label(k):
    k1, k2 = k
    if k1 == 0:
        return f"K = (0,{k2}): triple-orbit resonance at I = 0"
    return f"K = (1,{k2}) & mirror (1,{k1 - k2}): loop-orbit chain"


HOWTO = (
    "How to read (a)-(f):\n"
    r"each curve is $\mathbf{k}\cdot\bar\Omega$ along the HH energy surface:" "\n"
    "Toda tori with H_T + h₀ = E, labelled by u.\n"
    "Where a curve crosses 0 the torus is resonant\n"
    "with K = k. It matters only if |h_K| ≠ 0:\n"
    "the 3-fold symmetry makes most h_k vanish,\n"
    "so only the marked zeros carry islands.\n\n"
    "Dashed → solid: the h₀ frequency shift moves\n"
    "the zeros inward; (1,−4) exists only with it.\n\n"
    "(g)-(i): pendulum H = ½ G p² + 2|h_K| cos(...)\n"
    "for each marked resonance; mirror pairs\n"
    "(u → −u) have identical values.")


def plot(results):
    """Two figures.
    resonances_kOmega__zeros: the note's plot of k.Omega along each HH energy surface, one panel per E
      (dashed: bare Toda Omega, zeroth order; solid: Omegabar = Omega + dh0/dJ, first order);
      markers = resonances that survive (|h_K| > 1e-9).
    resonances_kOmega__pendulum: pendulum ingredients of every resonance found, vs E."""
    import matplotlib as mpl
    ps.use()
    ks = [(0, 1), (1, -4), (1, -5), (1, -6), (1, -7), (1, -8), (1, -10), (1, -12), (1, -16)]
    cmap = plt.get_cmap("plasma")
    kcol = {(0, 1): "k"}
    for j, k in enumerate(ks[1:]):
        kcol[k] = cmap(0.05 + 0.8 * j / (len(ks) - 2))
    # ---------------------------------------------------------------- figure 1: zeros of k.Omega
    fig, axs = plt.subplots(2, 3, figsize=(15, 9.6), layout="constrained", sharey=True)
    top = list(axs.ravel())
    for a, res in zip(top, results):
        u = res["us"]
        for k in ks:
            a.plot(u, res["Om"] @ np.array(k), "--", color=kcol[k], lw=0.9, alpha=0.8)
            a.plot(u, res["Ob"] @ np.array(k), "-", color=kcol[k], lw=1.5)
        a.axhline(0, color="k", lw=0.8)
        done = set()
        for r in res["res"]:
            kc = _canonical_k(r["k"])
            m, c = RES_STYLE.get(kc, ("D", "0.3"))
            a.plot(r["u"], 0, m, ms=6 if kc == (0, 6) else 10, mfc=c, mec="k", mew=0.8,
                   zorder=6 if kc == (0, 6) else 5)
            key = (kc, round(r["u"], 3))
            if key in done or kc == (0, 6):
                continue
            done.add(key)
            txt = (f"(0,3), (0,6)" if kc == (0, 3) else f"({r['k'][0]},{r['k'][1]})")
            a.annotate(txt, (r["u"], 0), xytext=(0, 12 if kc != (1, -7) else -16),
                       textcoords="offset points", ha="center", fontsize=8,
                       bbox=dict(fc="w", ec="none", alpha=0.8, pad=0.5))
        a.set_ylim(-0.6, 0.6)
        a.set_xlim(-1, 1)
        a.set_title(f"HH energy E = {res['E']:.4f}")
        a.set_xlabel("u = I / I_max on the Toda torus family")
        if a in (top[0], top[3]):
            a.set_ylabel(r"$\mathbf{k}\cdot\Omega$   (torus resonant with k where = 0)")
    for a, lab in zip(top, "abcdef"):
        a.set_title(f"({lab}) " + a.get_title())
    # colour of each k = (1, k2) curve: a discrete colour bar
    k1s = ks[1:]
    dcmap = mpl.colors.ListedColormap([kcol[k] for k in k1s])
    norm = mpl.colors.BoundaryNorm(np.arange(len(k1s) + 1), len(k1s))
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=dcmap), ax=top, shrink=0.6, aspect=25,
                      ticks=np.arange(len(k1s)) + 0.5)
    cb.ax.set_yticklabels([f"({k[0]}, {k[1]})" for k in k1s])
    cb.set_label("curve colour: k = (k₁, k₂)")
    hk = [plt.Line2D([], [], color="k", lw=1.5, label=r"k = (0, 1): the slow frequency $\bar\Omega_2$"),
          plt.Line2D([], [], color="0.4", ls="-", lw=1.5,
                     label=r"solid: 1st-order PT, $\mathbf{k}\cdot\bar\Omega$ with $\bar\Omega = \Omega + \partial h_0/\partial J$"),
          plt.Line2D([], [], color="0.4", ls="--", lw=0.9, label=r"dashed: 0th order (Toda), $\mathbf{k}\cdot\Omega$")]
    hk += [plt.Line2D([], [], ls="none", marker=RES_STYLE[k][0], mfc=RES_STYLE[k][1], mec="k", ms=8,
                      label="resonance with |h_K| > 1e-9: " + _res_label(k)) for k in RES_STYLE]
    fig.legend(handles=hk, loc="outside lower center", ncol=2, fontsize=9)
    fig.suptitle("Where first-order Toda perturbation theory puts HH's resonances: zeros of "
                 r"$\mathbf{k}\cdot\bar\Omega$ along each HH energy surface"
                 "\n(u = −1: ccw loop orbit, u = 0: resonant torus I = 0, u = +1: cw loop orbit)", fontsize=12)
    fig.savefig(ps.figpath("resonances_kOmega__zeros.png"))
    plt.close(fig)
    # ---------------------------------------------------------------- figure 2: pendulum model vs E
    fig, bot = plt.subplots(1, 3, figsize=(15, 5.2), layout="constrained")
    pts = {}
    for res in results:
        seen = set()
        for r in res["res"]:
            kc = _canonical_k(r["k"])
            if kc in seen:
                continue
            seen.add(kc)
            pts.setdefault(kc, []).append((res["E"], r["hK"], r["G"], r["dp"]))
    for kc, v in sorted(pts.items()):
        v = np.array(v)
        m, c = RES_STYLE.get(kc, ("D", "0.3"))
        kw = dict(marker=m, color=c, mec="k", mew=0.6, ms=7, lw=1.2, ls="--", label=_res_label(kc))
        bot[0].semilogy(v[:, 0], v[:, 1], **kw)
        bot[1].plot(v[:, 0], v[:, 2], **kw)
        bot[2].semilogy(v[:, 0], v[:, 3], **kw)
    bot[0].set(xlabel="HH energy E", ylabel="|h_K|   (HH energy units)",
               title="(a) Resonance strength: Fourier amplitude |h_K| of Δ")
    bot[1].set(xlabel="HH energy E",
               ylabel=r"$G = \mathbf{K}\cdot(\partial\bar\Omega/\partial \mathbf{J})\cdot\mathbf{K}$",
               title="(b) Pendulum 'mass' G (twist along K)")
    bot[2].set(xlabel="HH energy E", ylabel="Δp = 2 √(2|h_K| / |G|)   (HH action units)",
               title="(c) Island half-width Δp in the resonant action")
    h, l = bot[0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside lower center", ncol=2, fontsize=9)
    fig.suptitle("1st-order PT pendulum model H = ½ G p² + 2|h_K| cos(K·θ + arg h_K) of each resonance "
                 "found, vs HH energy (mirror pairs u → −u have identical values)", fontsize=12)
    fig.savefig(ps.figpath("resonances_kOmega__pendulum.png"))
    plt.close(fig)


if __name__ == "__main__":
    main()

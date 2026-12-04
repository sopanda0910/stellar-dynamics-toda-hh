"""Independent checks of the methodology: torus mapping, action-angle variables, Fourier coefficients,
first/second-order and resonant perturbation theory.

Parts (python scripts/method_checks.py <part> ...; each writes results/method_checks_<part>.txt):
  grid     stored member grids: dJ/d(E,I) (splines of J) x B (stored frequencies) = identity; symmetry of the
           second-order Hessian dOmegabar/dJ; mirror relation u -> -u on every node.
  canon    canonicity of (theta, J): Poisson brackets {theta_i, J_j} = delta_ij, {theta_1, theta_2} = 0,
           {J_1, J_2} = 0 by finite differences of the full map z -> (theta(z), J(z)), on both sides of u = 0
           and on both halves of the torus (p_x > 0 and < 0).
  cross    which frequency combination the section x = 0, p_x > 0 counts, on each side of u = 0, and the
           section rotation number about the loop centre, against the stored frequencies.
  fourier  h_k from a windowed time average of Delta'' along an orbit, theta(t) = Omega t, against the stored
           angle-grid FFT (both sides of u = 0: tests the angle origin and the sign of the basis).
  eps      perturbation theory as an expansion: H_eps = member + eps Delta''. For eps = 1, 1/2, 1/4, 1/8 the
           section rotation number vs enclosed area of H_eps tori (numerical) against the resonant H_ref built
           with eps h_k (first order) and with eps h_k + eps^2 (H2, C) (second order). The first-order error must
           fall ~eps^2, the second-order error faster.
"""
import pickle
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from resonances import U, K1_MAX, K2_MAX, line_I, loop_centres  # noqa: E402
from structural_toda import params, rows_s  # noqa: E402
from todahh.potentials import (phi_hh, phi_toda, force_hh, force_toda, henon_integral,  # noqa: E402
                               POTENTIALS)
from todahh.toda_torus import TodaTorus, section_point, x_h  # noqa: E402
from todahh import fastint  # noqa: E402

OUT = []
K7 = "--k7" in sys.argv


def say(s=""):
    print(s, flush=True)
    OUT.append(s)


def load(E, name="structural_rows_k7.pkl"):
    R = pickle.loads((ROOT / "results" / name).read_bytes())
    return sorted([o for o in R if abs(o["E"] - E) < 1e-4 and o["rows"] is not None], key=lambda r: r["E_T"])


def y_of_u(E_T, u):
    ya, yb, Imax = loop_centres(E_T)
    return brentq(lambda yy: line_I(E_T, yy) - u * Imax, ya, yb, xtol=1e-14)


# ======================================================================= grid
def part_grid():
    from second_order import Grid2
    from fix_mirror_rows import mirror
    for name in ("structural_rows.pkl", "structural_rows_k7.pkl"):
        for E in (1 / 12, 0.105, 0.125):
            rs = load(E, name)
            g = Grid2(rs, keep_k1_zero=False, u_min=-0.97)
            ej, eh = [], []
            for e in g.ET[1:-1]:
                for u in U[2:-2]:
                    M = np.array([g.d_EI("J1", e, u), g.d_EI("J2", e, u)], float)
                    ej.append(np.abs(M @ g.B(e, u) - np.eye(2)).max())
                    Hs = g.hessian_order(e, u, 2)
                    eh.append(abs(Hs[0, 1] - Hs[1, 0]) / np.abs(Hs).max())
            em = {}
            for r in rs:
                T = r["rows"]; us = np.array([t["u"] for t in T])
                for t in T:
                    if t["u"] >= 0:
                        continue
                    p = T[int(np.argmin(np.abs(us + t["u"])))]
                    m = mirror(p, t["u"])
                    for k in ("J", "Om", "OmI", "h"):
                        sc = np.abs(np.asarray(p[k])).max()
                        em[k] = max(em.get(k, 0), np.abs(np.asarray(m[k]) - np.asarray(t[k])).max() / sc)
            say(f"{name:24s} E={E:.4f}: |dJ/d(E,I) . B - 1| max {max(ej):.1e} median {np.median(ej):.1e};  "
                f"Hessian asymmetry (2nd order) max {max(eh):.1e};  mirror rel. err " +
                " ".join(f"{k} {v:.0e}" for k, v in em.items()))


# ====================================================================== canon
def action_angles(z, Vref, guess):
    E = 0.5 * (z[2] ** 2 + z[3] ** 2) + phi_toda(z[0], z[1])
    I = float(henon_integral(z))
    ya, yb, _ = loop_centres(E)
    y = brentq(lambda yy: line_I(E, yy) - I, ya, yb, xtol=1e-14)
    T = TodaTorus(section_point(E, y, 0.0), ref=Vref)
    return T.angles_of(z, guess=guess), T.J


def part_canon(E_T=0.1, h=1e-5):
    S = np.block([[np.zeros((2, 2)), np.eye(2)], [-np.eye(2), np.zeros((2, 2))]])
    for u in (0.6, 0.2, -0.3, -0.7):
        T0 = TodaTorus(section_point(E_T, y_of_u(E_T, u), 0.0))
        for th in ((0.7, 2.0), (3.6, 4.4), (0.2, 0.3), (6.1, 5.0), (0.1, 3.3)):
            z = T0.point(th)
            D = np.zeros((4, 4))
            for j in range(4):
                dz = np.zeros(4); dz[j] = h
                tp, Jp = action_angles(z + dz, T0.V, th)
                tm, Jm = action_angles(z - dz, T0.V, th)
                dth = (tp - tm + np.pi) % (2 * np.pi) - np.pi
                D[:, j] = np.concatenate([dth, Jp - Jm]) / (2 * h)
            P = D @ S @ D.T
            err = np.abs(P - S).max()
            say(f"E_T={E_T} u={u:+.1f} theta=({th[0]:.1f},{th[1]:.1f}) px={z[2]:+.3f}:  max|{{.,.}} - canonical| "
                f"= {err:.1e}   {{th1,J1}} {P[0, 2]:+.6f} {{th2,J2}} {P[1, 3]:+.6f} {{th1,th2}} {P[0, 1]:+.1e} "
                f"{{J1,J2}} {P[2, 3]:+.1e} {{th1,J2}} {P[0, 3]:+.1e}")


# ====================================================================== cross
def toda_rhs(t, w):
    fx, fy = force_toda(w[0], w[1])
    return [w[2], w[3], fx, fy]


def _ev(t, w):
    return w[0]
_ev.direction = 1


def part_cross(E=0.105, t_end=3000.0):
    rs = load(E)
    r = rs[len(rs) // 2]
    E_T = r["E_T"]
    ya, yb, _ = loop_centres(E_T)
    for u in (0.8, 0.4, 0.1, -0.1, -0.4, -0.8):
        j = int(np.argmin(np.abs(U - u))); u = U[j]; t = r["rows"][j]
        z0 = section_point(E_T, y_of_u(E_T, u), 0.0)
        s = solve_ivp(toda_rhs, (0, t_end), z0, method="DOP853", rtol=1e-11, atol=1e-12, events=_ev)
        tc = s.t_events[0]; yc = s.y_events[0]
        wc = 2 * np.pi * (len(tc) - 1) / (tc[-1] - tc[0])
        O1, O2 = t["Om"]
        combos = {"O1": O1, "O1+O2": O1 + O2, "O1-O2": O1 - O2, "O1+2O2": O1 + 2 * O2}
        best = min(combos, key=lambda k: abs(combos[k] - wc))
        out = f"u={u:+.1f}: crossing freq {wc:.6f};  Om = ({O1:.6f}, {O2:+.6f}) -> best {best} ({combos[best]:.6f})"
        # rotation number about each loop centre (only meaningful for the centre the curve encloses)
        for lab, yc0 in (("cw", yb), ("ccw", ya)):
            ang = np.unwrap(np.arctan2(yc[:, 3], yc[:, 1] - yc0))
            if abs(ang[-1] - ang[0]) / (2 * np.pi * len(ang)) > 0.004:
                d = np.diff(ang); tt = (np.arange(len(d)) + 0.5) / len(d); w = np.exp(-1 / (tt * (1 - tt)))
                rho = abs((w @ d) / w.sum() / (2 * np.pi))
                pred = {"O2/(O1+O2)": O2 / (O1 + O2), "|O2|/O1": abs(O2) / O1}
                out += f"  | about {lab} loop rho {rho:.6f}: " + ", ".join(f"{k} {v:.6f}" for k, v in pred.items())
        say(out)


# ==================================================================== fourier
def part_fourier(E=0.105, t_end=4000.0, dt=0.05):
    a, kap, _ = params(E)
    fn = lambda X, Y: phi_hh(X / a, Y / a) / kap - phi_toda(X, Y)
    rs = load(E)
    r = rs[len(rs) // 2]
    E_T = r["E_T"]
    for u in (0.5, -0.5):
        j = int(np.argmin(np.abs(U - u))); u = U[j]; t = r["rows"][j]
        z0 = section_point(E_T, y_of_u(E_T, u), 0.0)
        tt = np.arange(0, t_end, dt)
        s = solve_ivp(toda_rhs, (0, t_end), z0, method="DOP853", rtol=1e-11, atol=1e-12, t_eval=tt)
        D = fn(s.y[0], s.y[1])
        w = np.sin(np.pi * tt / t_end) ** 2
        Om = np.asarray(t["Om"])
        say(f"u={u:+.1f}  (E_T={E_T:.5f}, Om = {Om})")
        for k in ((0, 0), (0, 3), (1, -4), (1, -1), (2, -1), (3, 0), (4, -2), (4, 2), (5, -10), (7, 1)):
            hk = (w * D * np.exp(-1j * (k[0] * Om[0] + k[1] * Om[1]) * tt)).sum() / w.sum()
            hs = t["h7"][k[0] + 7, k[1] + K2_MAX]
            say(f"   k={str(k):9s} time average {hk.real:+.5e}{hk.imag:+.5e}i   grid FFT {hs.real:+.5e}{hs.imag:+.5e}i"
                f"   |diff|/max|h| {abs(hk - hs) / np.abs(t['h7']).max():.1e}")


# ======================================================================== eps
def eps_potential(a, kap, eps):
    def phi(x, y):
        return (1 - eps) * phi_toda(x, y) + eps * phi_hh(x / a, y / a) / kap

    def force(x, y):
        tx, ty = force_toda(x, y)
        hx, hy = force_hh(x / a, y / a)
        return (1 - eps) * tx + eps * hx / (a * kap), (1 - eps) * ty + eps * hy / (a * kap)

    def hess(x, y):
        t = fastint.hessian_toda(x, y); hh = fastint.hessian_hh(x / a, y / a)
        return tuple((1 - eps) * ti + eps * hi / (a * a * kap) for ti, hi in zip(t, hh))
    return phi, force, hess


def fixed_point(phi, force, E2, z, k=1):
    def rhs(t, w):
        fx, fy = force(w[0], w[1])
        return [w[2], w[3], fx, fy]

    def mp(z):
        w0 = [0, z[0], np.sqrt(2 * (E2 - phi(0, z[0])) - z[1] ** 2), z[1]]
        s = solve_ivp(rhs, (0, 60), w0, method="DOP853", rtol=1e-12, atol=1e-13, events=_ev)
        return s.y_events[0][s.t_events[0] > 1e-3][k - 1][[1, 3]]
    z = np.array(z, float)
    for _ in range(25):
        F = mp(z) - z
        if np.abs(F).max() < 1e-11:
            break
        J = np.empty((2, 2))
        for j in range(2):
            d = np.zeros(2); d[j] = 1e-7
            J[:, j] = (mp(z + d) - mp(z - d)) / 2e-7
        z = z - np.linalg.solve(J - np.eye(2), F)
    return z


def measure(phi, force, hess, E2, centres, n_dir=6, n_r=24, t_run=3000.0):
    from resonant_reference import birkhoff_rho, polygon_area
    POTENTIALS["eps"] = (phi, force)
    fastint.HESSIANS["eps"] = hess
    pts = []
    for name in ("loop", "isl"):
        y0, p0 = centres[name]
        for th in np.linspace(0, 2 * np.pi, n_dir, endpoint=False) + 0.13:
            rs = np.linspace(0, 1.5, 6001)
            y, p = y0 + rs * np.cos(th), p0 + rs * np.sin(th)
            ok = 2 * (E2 - phi(0.0, y)) - p * p > 0
            rmax = rs[np.argmin(ok)] if not ok.all() else rs[-1]
            for rr in np.linspace(0.01 * rmax, 0.97 * rmax, n_r):
                yy, pp = y0 + rr * np.cos(th), p0 + rr * np.sin(th)
                pts.append([0.0, yy, np.sqrt(2 * (E2 - phi(0.0, yy)) - pp * pp), pp])
    fastint.R_ESCAPE = 20.0
    r = fastint.run(np.array(pts), t_run, pot="eps", tangent=True, record_sos=True, dt=0.02)
    k, t, y, py = r["sos"]
    o = np.lexsort((t, k)); k, y, py = k[o], y[o], py[o]
    out = {"loop": [], "isl": []}
    for i in range(len(pts)):
        s = k == i
        if s.sum() < 200 or not (r["sali_min"][i] > 1e-6):
            continue
        yi, pi = y[s], py[s]
        for name in ("isl", "loop"):          # island first, as hh_measure
            y0, p0 = centres[name]
            wind = np.unwrap(np.arctan2(pi - p0, yi - y0))
            if abs(wind[-1] - wind[0]) / (2 * np.pi * len(wind)) > 0.004:
                out[name].append((polygon_area(yi, pi, y0, p0), abs(birkhoff_rho(np.arctan2(pi - p0, yi - y0)))))
                break
    return {k: np.array(sorted(v)) for k, v in out.items()}


def part_eps(E=0.105, epss=(1.0, 0.5, 0.25, 0.125)):
    from resonant_reference import ResonantReference
    from second_order_full import C_field
    import resonances
    a, kap, _ = params(E)
    E2 = E / kap
    if K7:
        import chaotic_layer as cl           # patches K1_MAX = 7 into every loaded module
        rs = cl.load_rows(E)
    else:
        rs = load(E, "structural_rows.pkl")
    K1 = resonances.K1_MAX
    ref = ResonantReference(rs, E2)
    g = ref.g
    from scipy.interpolate import RectBivariateSpline as RBS
    E2d, U2d = np.meshgrid(g.ET, U, indexing="ij")
    H03 = np.array([[t["h"][K1, K2_MAX + 3] for t in r["rows"]] for r in rs])
    C = C_field(rs, g, (0, 3), [(e, u) for e in g.ET for u in U], -0.97).reshape(len(g.ET), len(U))
    h0 = g.q["h0"]
    H2 = np.array([[g.v("H2", e, u) for u in U] for e in g.ET])
    fam = np.loadtxt(ROOT / "results" / "periodic_families_hh.txt")
    f = lambda kk, c: float(np.interp(E, fam[fam[:, 0] == kk][:, 1], fam[fam[:, 0] == kk][:, c]))
    zl = np.array([a * f(0, 2), 0.0])                      # HH (x, p) -> member (X = a x, P = p / sqrt(kappa))
    zi = np.array([a * f(2, 2), abs(f(2, 3)) / np.sqrt(kap)])
    say(f"E = {E} (member energy {E2:.5f}, a = {a:.4f}, kappa = {kap:.4f});  errors = predicted - measured rho")
    for eps in epss:
        phi, force, hess = eps_potential(a, kap, eps)
        zl = fixed_point(phi, force, E2, zl)
        zi = fixed_point(phi, force, E2, zi)
        cache = ROOT / "results" / "method_checks_eps_meas.pkl"
        mem = pickle.loads(cache.read_bytes()) if cache.exists() else {}
        key = (round(E, 5), eps)
        if key not in mem:
            mem[key] = measure(phi, force, hess, E2, {"loop": tuple(zl), "isl": tuple(zi)})
            cache.write_bytes(pickle.dumps(mem))
        M = mem[key]
        line = f"eps={eps:.3f}: loop centre ({zl[0]:+.4f}) island centre ({zi[0]:+.4f},{zi[1]:+.4f}); " \
               f"{len(M['loop'])} loop / {len(M['isl'])} island tori"
        say(line)
        for order in (1, 2):
            Hb = E2d + eps * h0 + (eps ** 2 * H2 if order == 2 else 0.0)
            A = np.abs(eps * H03 + (eps ** 2 * C if order == 2 else 0.0))
            g.sp["Hbar"] = RBS(g.ET, U, Hb, kx=3, ky=3)
            g.sp["A"] = RBS(g.ET, U, A, kx=3, ky=3)
            fm = ref.family()
            for kind, mk in (("circ", "loop"), ("lib", "isl")):
                if kind not in fm or not len(M[mk]):
                    continue
                pa = np.array([q["area"] for q in fm[kind]]); pr = np.array([q["rho"] for q in fm[kind]])
                o = np.argsort(pa); pa, pr = pa[o], pr[o]
                ma, mr = M[mk][:, 0], M[mk][:, 1]
                sel = (ma > 0.1 * pa.max()) & (ma < 0.8 * pa.max())
                if not sel.any():
                    continue
                err = np.interp(ma[sel], pa, pr) - mr[sel]
                say(f"    order {order} {mk:4s}: separatrix area {pa.max():.4f};  rho error over 10-80% of it: "
                    f"median {np.median(err):+.2e}  median|.| {np.median(np.abs(err)):.2e}  (n={sel.sum()})")


def _parse_eps(fname):
    """{(side, order): (eps array, median |error| array)} from results/method_checks_eps*.txt."""
    import re
    out, eps = {}, None
    for line in (ROOT / "results" / fname).read_text().splitlines():
        m = re.match(r"eps=([\d.]+):", line)
        if m:
            eps = float(m.group(1)); continue
        m = re.match(r"\s+order (\d) (loop|isl)\s*:.*median\|\.\| ([\d.e+-]+)", line)
        if m and eps is not None:
            out.setdefault((m.group(2), int(m.group(1))), []).append((eps, float(m.group(3))))
    return {k: np.array(v).T for k, v in out.items()}


def part_plot():
    """Figures of the audit (redraw only, from results/method_checks_*.txt and the stored grid):
    method_checks__eps_scaling.png, method_checks__crossing.png."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from todahh import plotstyle as ps
    ps.use()
    k3, k7 = _parse_eps("method_checks_eps.txt"), _parse_eps("method_checks_eps_k7.txt")
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.6), layout="constrained", sharey=True)
    for a, side, lab in ((ax[0], "loop", "loop side (tori around the loop orbit)"),
                         (ax[1], "isl", "inside the triple-orbit island")):
        e1, r1 = k7[(side, 1)]
        a.loglog(e1, r1, "o--", color="C0", label="1st-order PT")
        e2, r2 = k3[(side, 2)]
        a.loglog(e2, r2, "s:", color="C3", label="2nd-order PT, harmonics k₁ ≤ 3")
        e2, r2 = k7[(side, 2)]
        a.loglog(e2, r2, "D-", color="C2", label="2nd-order PT, harmonics k₁ ≤ 7")
        es = np.array([0.1, 1.0])
        for p_, ls in ((2, "-"), (3, "-.")):
            a.loglog(es, r1[0] * es ** p_, ls, color="0.6", lw=0.8, label=f"∝ ε{'²' if p_ == 2 else '³'}")
        a.set(xlabel="perturbation strength ε  (H_ε = member + εΔ″;  ε = 1 is HH)", title=lab)
        a.legend(fontsize=8, loc="lower right")
    ax[0].set_ylabel("median |ρ_predicted − ρ_numerical|")
    fig.suptitle("Perturbation theory as an expansion in ε: error of the predicted rotation number vs numerically "
                 "integrated H_ε tori (HH energy E = 0.105)", fontsize=10.5)
    fig.savefig(ps.figpath("method_checks__eps_scaling.png"))
    plt.close(fig)

    # crossing frequency of x = 0, p_x > 0 against the stored frequencies along one E_T row
    import re
    rs = load(0.105)
    r = rs[len(rs) // 2]
    us = np.array([t["u"] for t in r["rows"]])
    Om = np.array([t["Om"] for t in r["rows"]])
    pts = []
    for line in (ROOT / "results" / "method_checks_cross.txt").read_text().splitlines():
        m = re.match(r"u=([+-][\d.]+): crossing freq ([\d.]+)", line)
        if m:
            pts.append((U[int(np.argmin(np.abs(U - float(m.group(1)))))], float(m.group(2))))   # the grid node used
    pts = np.array(pts)
    fig, a = plt.subplots(figsize=(6.4, 4.4), layout="constrained")
    a.plot(us, Om[:, 0], "--", color="C0", label="Ω₁ (Toda torus, exact)")
    a.plot(us, Om.sum(1), "-", color="C1", label="Ω₁ + Ω₂ (Toda torus, exact)")
    a.plot(pts[:, 0], pts[:, 1], "ko", ms=6, label="crossing rate of x = 0, p_x > 0\n(numerical Toda orbits)")
    a.axvline(0, color="0.6", lw=0.8)
    a.set(xlabel="u = I / I_max  (−1, +1: the two loop orbits; 0: resonant torus)",
          ylabel="frequency (member time units)",
          title=f"Which frequency the section counts: member tori, Toda energy E_T = {r['E_T']:.3f}"
                + chr(10) + "(row of the HH E = 0.105 grid)")
    a.legend(fontsize=8)
    fig.savefig(ps.figpath("method_checks__crossing.png"))
    plt.close(fig)
    say("wrote method_checks__eps_scaling.png, method_checks__crossing.png")


if __name__ == "__main__":
    parts = [a for a in sys.argv[1:] if not a.startswith("-")] or ["grid", "canon", "cross", "fourier", "eps"]
    if parts == ["plot"]:
        part_plot()
        sys.exit()
    for p in parts:
        OUT.clear()
        say(f"== {p}")
        globals()[f"part_{p}"]()
        (ROOT / "results" / f"method_checks_{p}{'_k7' if K7 and p == 'eps' else ''}.txt").write_text("\n".join(OUT) + "\n")

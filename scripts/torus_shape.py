"""Torus-shape test of the resonant reference H_ref (suggested by the collaborator's perturbed-torus diagnostics,
docs/sections/collaborator_comparison.md section 4).

All other tests of the theory compare rotation numbers vs enclosed areas (frequencies). This one compares SHAPES:
the section curve x = 0, p_x > 0 of a predicted torus against the section curve of a numerically integrated orbit.

H_ref = Hbar(J) + 2A(J) cos 3theta2 is the normal form: its tori are curves in the NEW variables (J', theta'). In the
member's own action-angle variables a torus of the full Hamiltonian is, to first order,
    J = J' - dw/dtheta,   dw/dtheta = sum_k k h_k e^{ik.theta} / (k.Omega)      (w = sum h_k e^{ik.theta}/(i k.Omega)),
over the non-resonant k (k1 != 0, |k.Omega| > 0.02 Omega1; the (0,3m) terms are inside H_ref). Three predictions
of the same section curve are compared with the numerical one:
    member  zeroth order: the exact member (Toda) torus through the launch point, J constant;
    Href    H_ref's torus taken as a torus in the member variables (normal form, no generator);
    Href+w  H_ref's torus mapped back with the first-order generator (linearised: z(J+dJ, theta) = z + dz/dJ dJ,
            dz/dJ from neighbouring member tori in the stored basis).
The numerical orbit is launched on each predicted curve. Error = rms distance of the predicted points from the
numerical section curve (a polygon through its crossings ordered by angle), divided by the rms radius of the
curve. Run for H_eps = member + eps Delta'' (eps = 1 is HH), which gives the order: errors ~ eps for 'member' and
'Href', ~ eps^2 for 'Href+w' if the construction is right.

Writes results/torus_shape.txt, figures/09_method_checks/method_checks__torus_shape{,_scaling}.png
Usage: python scripts/torus_shape.py [--plot]
"""
import pickle
import sys
from multiprocessing import Pool
from pathlib import Path

if "--k7" not in sys.argv:
    sys.argv.append("--k7")                 # resonances.py: k1 <= 7 harmonics everywhere (required at 2nd order)
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import RectBivariateSpline as RBS
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from resonances import U, K1_MAX, K2_MAX, load_rows_file, line_I, loop_centres  # noqa: E402
from structural_toda import params  # noqa: E402
from todahh.toda_torus import TodaTorus, section_point, _refine  # noqa: E402
from todahh.potentials import phi_toda, henon_integral  # noqa: E402

E_HH = 0.105
EPSS = (1.0, 0.5, 0.25)
CAL = "--cal" in sys.argv          # island torus of the CALIBRATED H_ref at eps = 1 (results/torus_shape_cal.*)
if CAL:
    EPSS = (1.0,)
TAG = "_cal" if CAL else ""
NPTS = 96
KK1, KK2 = np.meshgrid(np.arange(-K1_MAX, K1_MAX + 1), np.arange(-K2_MAX, K2_MAX + 1), indexing="ij")


# ------------------------------------------------------------------ member tori in the stored basis
def torus_at(ET, u, Om, OmI):
    """Member torus at (E_T, u), lattice V = 2 pi B^-1 from the (interpolated) stored frequencies, polished."""
    ya, yb, Imax = loop_centres(ET)
    y = brentq(lambda yy: line_I(ET, yy) - u * Imax, ya, yb, xtol=1e-14)
    z0 = section_point(ET, y, 0.0)
    V = 2 * np.pi * np.linalg.inv(np.array([[Om[0], OmI[0]], [Om[1], OmI[1]]]))
    cols = [_refine(z0, T0, S0)[:2] for T0, S0 in V.T]
    T = object.__new__(TodaTorus)
    T.z0, T.E = z0, ET
    T.set_basis(np.array(cols).T)
    return T


def cross_theta1(zfun):
    """theta1 with x = 0, p_x > 0 on the curve theta1 -> zfun(theta1)."""
    th = np.linspace(0, 2 * np.pi, 49)
    Z = np.array([zfun(t) for t in th])
    for i in range(48):
        if Z[i, 0] < 0 <= Z[i + 1, 0] and Z[i, 2] + Z[i + 1, 2] > 0:
            t = brentq(lambda t: zfun(t)[0], th[i], th[i + 1], xtol=1e-12)
            return zfun(t)
    raise RuntimeError("no section crossing")


def point_task(args):
    """One point of a predicted section curve. args: theta2, base (ET,u,Om,OmI), neighbours [(ET,u,Om,OmI)] x2,
    hk (complex array of h_k at the base), eps, hstep."""
    th2, base, nbrs, hk, eps, hstep = args
    try:
        return _point(th2, base, nbrs, hk, eps, hstep)
    except (RuntimeError, ValueError, np.linalg.LinAlgError):
        return np.full(4, np.nan)


def _point(th2, base, nbrs, hk, eps, hstep):
    T0 = torus_at(*base)
    if nbrs is None:                         # 'Href': no generator
        return cross_theta1(lambda t: T0.point([t, th2]))
    Ts = [torus_at(*n) for n in nbrs]
    Om = T0.Omega
    div = KK1 * Om[0] + KK2 * Om[1]
    use = (KK1 != 0) & (np.abs(div) > 0.02 * Om[0])
    c = np.where(use, eps * hk / np.where(use, div, 1.0), 0.0)

    def zfun(t1):
        ph = np.exp(1j * (KK1 * t1 + KK2 * th2))
        dw = np.array([(KK1 * c * ph).sum().real, (KK2 * c * ph).sum().real])    # dw/dtheta
        dJ = -dw                                                                   # J = J' - dw/dtheta
        z0 = T0.point([t1, th2])
        dz = [(T.point([t1, th2]) - z0) / hstep for T in Ts]
        return z0 + dJ[0] * dz[0] + dJ[1] * dz[1]
    return cross_theta1(zfun)


def member_curve(z, t_end=600.0):
    """Zeroth order: section curve of the exact member (Toda) torus through phase-space point z, from the Toda orbit
    through z (integrable, so its crossings trace the torus's section curve exactly)."""
    from todahh.potentials import force_toda
    def rhs(t, w):
        fx, fy = force_toda(w[0], w[1])
        return [w[2], w[3], fx, fy]
    ev = lambda t, w: w[0]
    ev.direction = 1
    s = solve_ivp(rhs, (0, t_end), z, method="DOP853", rtol=1e-11, atol=1e-12, events=ev)
    return s.y_events[0][s.t_events[0] > 1e-6][:, [1, 3]]


# ------------------------------------------------------------------ numerical orbit and distance
def hh_section(phi, force, E2, z, t_end=3000.0):
    def rhs(t, w):
        fx, fy = force(w[0], w[1])
        return [w[2], w[3], fx, fy]
    ev = lambda t, w: w[0]
    ev.direction = 1
    w0 = [0.0, z[0], np.sqrt(max(2 * (E2 - phi(0.0, z[0])) - z[1] ** 2, 0.0)), z[1]]
    s = solve_ivp(rhs, (0, t_end), w0, method="DOP853", rtol=1e-11, atol=1e-12, events=ev)
    return s.y_events[0][s.t_events[0] > 1e-6][:, [1, 3]]


def is_torus(P, H, nbin=36):
    """True if the numerical section points H go all the way round the predicted curve P (a torus, not a chain of
    islands): every angular bin about P's centroid is occupied."""
    c = P.mean(0)
    ang = np.arctan2(H[:, 1] - c[1], H[:, 0] - c[0])
    return len(H) > 100 and len(np.unique(np.floor((ang + np.pi) / (2 * np.pi) * nbin))) == nbin


def launch(phi, force, E2, P):
    """Numerical orbit launched on the predicted curve P: the first of several launch points whose orbit is a torus."""
    for i in (0, len(P) // 4, len(P) // 2, 3 * len(P) // 4, len(P) // 8, 5 * len(P) // 8):
        Hs = hh_section(phi, force, E2, P[i])
        if is_torus(P, Hs):
            return Hs, i
    return Hs, -1


def shape_error(P, H):
    """rms distance of predicted points P from the closed polygon through H (ordered by angle about P's centroid),
    over the rms radius of P."""
    c = P.mean(0)
    H = H[np.argsort(np.arctan2(*(H - c).T[::-1]))]
    A, B = H, np.roll(H, -1, axis=0)
    d = []
    for p in P:
        AB = B - A
        t = np.clip(((p - A) * AB).sum(1) / np.maximum((AB * AB).sum(1), 1e-30), 0, 1)
        d.append(np.min(np.hypot(*(A + t[:, None] * AB - p).T)))
    return np.sqrt(np.mean(np.square(d))) / np.sqrt(np.mean(((P - c) ** 2).sum(1)))


# ------------------------------------------------------------------ main
def main():
    from resonant_reference import ResonantReference
    from second_order_full import C_field
    from method_checks import eps_potential
    a, kap, _ = params(E_HH)
    E2 = E_HH / kap
    rs = sorted([o for o in load_rows_file("structural_rows.pkl") if abs(o["E"] - E_HH) < 1e-4 and o["rows"]],
                key=lambda r: r["E_T"])
    ref = ResonantReference(rs, E2)
    g = ref.g
    E2d, _ = np.meshgrid(g.ET, U, indexing="ij")
    H = np.array([[t["h"] for t in r["rows"]] for r in rs])                   # (ET, u, k1, k2)
    H03 = H[:, :, K1_MAX, K2_MAX + 3]
    C = C_field(rs, g, (0, 3), [(e, u) for e in g.ET for u in U], -0.97).reshape(len(g.ET), len(U))
    h0 = g.q["h0"]; H2 = np.array([[g.v("H2", e, u) for u in U] for e in g.ET])
    hre = {}; him = {}
    big = np.abs(H).max((0, 1)) > 1e-10 * np.abs(H).max()
    for i, j in zip(*np.nonzero(big)):
        hre[(i, j)] = RBS(g.ET, U, H[:, :, i, j].real); him[(i, j)] = RBS(g.ET, U, H[:, :, i, j].imag)

    def hk_at(ET, u):
        out = np.zeros(KK1.shape, complex)
        for (i, j) in hre:
            out[i, j] = hre[(i, j)].ev(ET, u) + 1j * him[(i, j)].ev(ET, u)
        return out

    def freqs(ET, u):
        return ([float(g.v("Om1", ET, u)), float(g.v("Om2", ET, u))],
                [float(g.v("OmI1", ET, u)), float(g.v("OmI2", ET, u))])

    def ET_on_line(J1, u):
        ET = 0.5 * (g.ET[0] + g.ET[-1])
        for _ in range(40):
            f = float(g.v("J1", ET, u)) - J1
            ET -= f / float(g.v("J1", ET, u, dE=1))
            if abs(f) < 1e-15:
                break
        return ET

    out, curves = [], {}
    with Pool(14) as pool:
        for eps in EPSS:
            phi, force, _ = eps_potential(a, kap, eps)
            g.sp["Hbar"] = RBS(g.ET, U, E2d + eps * h0 + eps ** 2 * H2, kx=3, ky=3)
            g.sp["A"] = RBS(g.ET, U, np.abs(eps * H03 + eps ** 2 * C), kx=3, ky=3)
            if CAL:                                   # same corrections as calibrated_reference.CalLayer.set_cal
                cal = pickle.loads((ROOT / "results" / f"calibrated_reference_E{E_HH:.4f}.pkl").read_bytes())["cal"]
                xg = g.q["J2"] - 0.5 * g.q["J1"]
                g.sp["Hbar"] = RBS(g.ET, U, E2d + h0 + H2 + cal["a"], kx=3, ky=3)
                g.sp["A"] = RBS(g.ET, U, (1 + cal["alpha"]) * np.abs(H03 + C) * np.exp(-cal["b"] * xg ** 2), kx=3, ky=3)
            fam = ref.family(n=60)
            picks = []
            for kind, fr in ((("lib", 0.5),) if CAL else (("circ", 0.35), ("circ", 0.7), ("lib", 0.5))):
                ts = fam[kind]; ar = np.array([t["area"] for t in ts])
                picks.append((kind, fr, ts[int(np.argmin(np.abs(ar - fr * ar.max())))]["J1"]))
            for kind, fr, J1 in picks:
                us = np.linspace(-0.97, 0.97, 389)
                ETs = np.array([ET_on_line(J1, abs(u)) for u in us])
                Hb = np.array([float(g.v("Hbar", e, abs(u))) for e, u in zip(ETs, us)])
                Aa = np.array([float(g.v("A", e, abs(u))) for e, u in zip(ETs, us)])
                c = (E2 - Hb) / (2 * Aa)
                cu = lambda u: np.interp(u, us, c)
                pts = []                                         # (theta2, u) on H_ref's level curve
                if kind == "circ":
                    pos = us > 0
                    ulo = brentq(lambda u: np.interp(u, us[pos], c[pos]) - 1, us[pos][0], 0.97)
                    uhi = brentq(lambda u: np.interp(u, us[pos], c[pos]) + 1, ulo, 0.97)
                    for th2 in np.linspace(0, 2 * np.pi, NPTS, endpoint=False) + 1e-3:     # full 2 pi: z depends on theta2 itself
                        cc = np.cos(3 * th2)
                        pts.append((th2, brentq(lambda u: np.interp(u, us[pos], c[pos]) - cc, ulo, uhi)))
                else:
                    um = brentq(lambda u: cu(u) + 1, 0.0, 0.97)
                    for s in np.linspace(0, 2 * np.pi, NPTS, endpoint=False) + 1e-3:
                        u = um * np.cos(s)
                        d = (np.pi - np.arccos(np.clip(cu(abs(u)), -1, 1))) / 3
                        pts.append((np.pi / 3 + np.sign(np.sin(s)) * d, u))
                for mode in ("Href", "Href+w"):
                    tasks = []
                    for th2, u in pts:
                        ET = ET_on_line(J1, abs(u))
                        base = (ET, u, *freqs(ET, u))
                        nb, hk, hs = None, None, None
                        if mode == "Href+w":
                            M = np.array([[g.v("J1", ET, u, dE=1), g.v("J1", ET, u, du=1)],
                                          [g.v("J2", ET, u, dE=1), g.v("J2", ET, u, du=1)]], float)
                            hs = 2e-4 * J1
                            nb = []
                            for k in range(2):
                                dEu = np.linalg.solve(M, hs * np.eye(2)[k])
                                e2, u2 = ET + dEu[0], u + dEu[1]
                                nb.append((e2, u2, *freqs(e2, u2)))
                            hk = hk_at(ET, u)
                        tasks.append((th2, base, nb, hk, eps, hs))
                    Z = np.array(pool.map(point_task, tasks, chunksize=2))
                    P = Z[np.isfinite(Z[:, 0])][:, [1, 3]]
                    if len(P) < len(Z):
                        print(f"   ({len(Z) - len(P)} of {len(Z)} points failed and were dropped)", flush=True)
                    Hs, il = launch(phi, force, E2, P)
                    err = shape_error(P, Hs) if il >= 0 else np.nan
                    if il < 0:
                        print("   (no launch point on this curve gives a torus: every orbit tried is chain-locked)", flush=True)
                    curves[(eps, kind, fr, mode)] = (P, Hs)
                    out.append((eps, kind, fr, mode, err))
                    print(f"eps={eps:.3f} {kind} {fr:.2f} {mode:7s}: shape error {err:.2e}", flush=True)
                # zeroth order: exact member torus through a point of the numerical orbit (loop side only: inside the
                # island the member torus through a point is a loop torus, not comparable)
                if kind == "lib":
                    continue
                P1 = curves[(eps, kind, fr, "Href+w")][1]
                z = np.array([0.0, P1[0, 0], 0.0, P1[0, 1]])
                ET0 = phi_toda(0.0, z[1]) + 0.5 * z[3] ** 2 + 0.5 * (2 * (E2 - phi(0.0, z[1])) - z[3] ** 2)
                z[2] = np.sqrt(2 * (ET0 - phi_toda(0.0, z[1])) - z[3] ** 2)
                Pm = member_curve(z)
                err = shape_error(Pm, curves[(eps, kind, fr, "Href+w")][1])
                curves[(eps, kind, fr, "member")] = (Pm, curves[(eps, kind, fr, "Href+w")][1])
                out.append((eps, kind, fr, "member", err))
                print(f"eps={eps:.3f} {kind} {fr:.2f} member : shape error {err:.2e}", flush=True)
                (ROOT / "results" / f"torus_shape{TAG}.pkl").write_bytes(pickle.dumps(dict(out=out, curves=curves, a=a, kap=kap)))
    (ROOT / "results" / f"torus_shape{TAG}.pkl").write_bytes(pickle.dumps(dict(out=out, curves=curves, a=a, kap=kap)))
    report(out)


def report(out):
    lines = [f"Torus-shape test at HH energy E = {E_HH} (member units; error = rms distance / rms radius of the curve)",
             "columns: eps, torus (side, fraction of separatrix area), member (0th order), H_ref (normal form), "
             "H_ref + first-order generator"]
    keys = sorted({(o[0], o[1], o[2]) for o in out}, key=lambda k: (-k[0], k[1], k[2]))
    for k in keys:
        e = {o[3]: o[4] for o in out if (o[0], o[1], o[2]) == k}
        lines.append(f"  eps={k[0]:.3f} {k[1]:4s} {k[2]:.2f}:  member {e.get('member', np.nan):.2e}  "
                     f"Href {e.get('Href', np.nan):.2e}  Href+w {e.get('Href+w', np.nan):.2e}")
    (ROOT / "results" / f"torus_shape{TAG}.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


def plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from todahh import plotstyle as ps
    ps.use()
    D = pickle.loads((ROOT / "results" / f"torus_shape{TAG}.pkl").read_bytes())
    cv, out = D["curves"], D["out"]
    sc_y, sc_p = 1 / D["a"], np.sqrt(D["kap"])            # member (Y, P_Y) -> HH (y, p_y)
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.8), layout="constrained")
    for a_, (kind, fr, lab) in zip(ax, (("circ", 0.35, "loop side, 35% of separatrix area"),
                                        ("circ", 0.7, "loop side, 70% of separatrix area"),
                                        ("lib", 0.5, "inside the triple-orbit island, 50% of separatrix area"))):
        for mode, st, col in (("member", ":", "C0"), ("Href", "--", "C1"), ("Href+w", "-", "C2")):
            if (1.0, kind, fr, mode) not in cv:
                continue
            P, Hs = cv[(1.0, kind, fr, mode)]
            if mode == "Href+w":
                a_.plot(Hs[:, 0] * sc_y, Hs[:, 1] * sc_p, ".", ms=1.5, color="0.3", label="HH orbit (numerical)")
            c0 = P.mean(0)
            P = P[np.argsort(np.arctan2(P[:, 1] - c0[1], P[:, 0] - c0[0]))]
            Pc = np.vstack([P, P[:1]])
            if mode == "member" and kind == "lib":
                continue
            a_.plot(Pc[:, 0] * sc_y, Pc[:, 1] * sc_p, st, color=col, lw=1.6,
                    label={"member": "0th order: member torus", "Href": "H_ref torus (normal form)",
                           "Href+w": "H_ref + 1st-order generator"}[mode])
        a_.set(title=f"HH energy E = {E_HH}: {lab}", xlabel=ps.SECTION_Y, ylabel=ps.SECTION_PY)
    ax[0].legend(fontsize=8)
    fig.suptitle("Shape of predicted tori vs a numerically integrated HH orbit launched on each (section x = 0, p_x > 0)",
                 fontsize=10.5)
    fig.savefig(ps.figpath("method_checks__torus_shape.png")); plt.close(fig)

    fig, ax = plt.subplots(1, 3, figsize=(14, 4.4), layout="constrained", sharey=True)
    for a_, (kind, fr, lab) in zip(ax, (("circ", 0.35, "loop side, 35%"), ("circ", 0.7, "loop side, 70%"),
                                        ("lib", 0.5, "island, 50%"))):
        for mode, mk, col, nm in (("member", "s:", "C0", "0th order: member torus"),
                                  ("Href", "o--", "C1", "H_ref torus (normal form)"),
                                  ("Href+w", "D-", "C2", "H_ref + 1st-order generator")):
            pts = sorted((o[0], o[4]) for o in out if (o[1], o[2], o[3]) == (kind, fr, mode))
            if not pts:
                continue
            e, v = np.array(pts).T
            a_.loglog(e, v, mk, color=col, label=nm)
        es = np.array([0.2, 1.0])
        ref_ = [o[4] for o in out if (o[0], o[1], o[2], o[3]) == (1.0, kind, fr, "Href")][0]
        a_.loglog(es, ref_ * es, "-", color="0.6", lw=0.8, label="∝ ε")
        a_.loglog(es, ref_ * es ** 2, "-.", color="0.6", lw=0.8, label="∝ ε²")
        a_.set(title=lab, xlabel="ε  (H_ε = member + εΔ″; ε = 1 is HH)")
    ax[0].set_ylabel("shape error (rms distance / rms radius)")
    ax[0].legend(fontsize=8)
    fig.suptitle(f"Torus-shape error vs perturbation strength ε (HH energy E = {E_HH})", fontsize=10.5)
    fig.savefig(ps.figpath("method_checks__torus_shape_scaling.png")); plt.close(fig)


if __name__ == "__main__":
    if "--plot" in sys.argv:
        report(pickle.loads((ROOT / "results" / f"torus_shape{TAG}.pkl").read_bytes())["out"])
        if not CAL:
            plot()
    else:
        main()
        if not CAL:
            plot()

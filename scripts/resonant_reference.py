"""An integrable reference that CONTAINS HH's main resonance.

    H_ref(J1, J2, theta2) = Hbar(J) + 2 A(J) cos(3 theta2),
    Hbar = H_m + h_0 + H2     (structural member + first- and second-order averages)
    A    = |h_(0,3) + C_(0,3)| (second-order resonant amplitude, on the whole grid)

in the structural member's action-angle variables (h_(0,3) is real and positive on
every torus, so no phase is needed). theta1 is absent, so J1 is conserved and H_ref is
exactly integrable. Unlike every Toda-foliation reference, its tori include the
triple-orbit island: librating tori inside the separatrix, circulating (loop-side)
tori outside.

Its own action-angle variables (1 DOF at fixed J1, along the line J1(E_T, u) = J1):
  c(u) = (E - Hbar(u)) / (2 A(u))   (the level set H_ref = E solved for cos 3 theta2)
  libration, one island:  Jl = (2 / 3pi) int_0^{u_m} (pi - arccos c) dJ2/du du,  c(u_m) = -1
  circulating (u > 0):    Jc = J2(u_lo) + int_{u_lo}^{u_hi} (1 - arccos(c)/pi) dJ2/du du
(Hbar is convex in J2 with its minimum on the resonant torus u = 0, and the line is
mirror-symmetric, u -> -u, J2 -> J1 - J2.)
Frequencies from the action function J(J1, E):  nu = 1 / dJ/dE,
Omega1' = -(dJ/dJ1) / (dJ/dE). Section rotation numbers (conventions of the repo):
island rho = nu / Omega1', loop side rho = nu / (Omega1' + nu).
Section areas (canonical, so directly comparable with HH): island 2 pi Jl,
loop side 2 pi (J1 - Jc); converted to HH units by sqrt(kappa) / a.

Test (this script): rotation number against enclosed section area, H_ref vs HH,
for the loop side and for the inside of the triple island, at E = 1/12, 0.105, 0.125.
The averaged theory (no island) and the pendulum (centre only) are shown for comparison.

Writes results/resonant_reference_E*.npz, results/hh_rho_area_E*.npz,
figures/07_resonant_reference_and_layer/resonant_reference.png

Usage: python scripts/resonant_reference.py          (all; HH orbits cached after first run)
       python scripts/resonant_reference.py --plot   (redraw from saved npz)
       --k7: member harmonics k1 <= 7 (results/structural_rows_k7.pkl) in Hbar_2 and C_03; outputs *_k7*.
             k1 <= 3 misses the largest fast harmonics and leaves an eps^2 error in the loop side's
             second-order average (scripts/method_checks.py eps, docs/sections/method_checks.md section 6).
"""
import pickle
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from resonances import U, K1_MAX, K2_MAX  # noqa: E402
from second_order import Grid2  # noqa: E402
from second_order_full import C_field  # noqa: E402
from todahh import fastint  # noqa: E402
from todahh import plotstyle as ps  # noqa: E402
from todahh.potentials import phi_hh  # noqa: E402

ENERGIES = [1 / 12, 0.105, 0.125]
FIT = {round(r[0], 5): r for r in np.loadtxt(ROOT / "results" / "toda_family_fit.txt")}
K7 = "--k7" in sys.argv
SUF = "_k7" if K7 else ""
if K7:                       # same switch as chaotic_layer.py: every module's K1_MAX -> 7
    for _mod in list(sys.modules.values()):
        if getattr(_mod, "K1_MAX", None) == 3 and hasattr(_mod, "K2_MAX"):
            _mod.K1_MAX = 7
XG, WG = leggauss(160)


class ResonantReference:
    def __init__(self, rows, E2, order=2, use_C=True):
        self.E2 = E2
        self.g = g = Grid2(rows, keep_k1_zero=False, u_min=-0.97)
        H03 = np.array([[t["h"][K1_MAX, K2_MAX + 3] for t in r["rows"]] for r in rows])
        A = H03
        if use_C:
            pts = [(e, u) for e in g.ET for u in U]
            A = H03 + C_field(rows, g, (0, 3), pts, -0.97).reshape(len(g.ET), len(U))
        g.sp["A"] = RectBivariateSpline(g.ET, U, np.abs(A), kx=3, ky=3)
        E2d, U2d = np.meshgrid(g.ET, U, indexing="ij")
        Hb = E2d + g.q["h0"] + (np.array([[g.v("H2", e, u) for u in U] for e in g.ET]) if order >= 2 else 0.0)
        g.sp["Hbar"] = RectBivariateSpline(g.ET, U, Hb, kx=3, ky=3)
        self.us = np.linspace(0.0, 0.97, 400)

    # ---------------------------------------------------------------- line J1 = const
    def line(self, J1):
        g, us = self.g, self.us
        ET = np.full_like(us, 0.5 * (g.ET[0] + g.ET[-1]))
        for _ in range(30):
            f = g.v("J1", ET, us) - J1
            ET = ET - f / g.v("J1", ET, us, dE=1)
            if np.abs(f).max() < 1e-15:
                break
        inside = (ET >= g.ET[0]) & (ET <= g.ET[-1])
        J2 = g.v("J2", ET, us); Hb = g.v("Hbar", ET, us); A = g.v("A", ET, us)
        return dict(ok=inside, J2=CubicSpline(us, J2), Hb=CubicSpline(us, Hb), A=CubicSpline(us, A),
                    umax=us[inside].max() if inside.any() else -1, J2arr=J2)

    def action(self, J1, E):
        """(kind, J, u-extent) of the H_ref torus with this J1 at energy E."""
        L = self.line(J1)
        c = lambda u: (E - L["Hb"](u)) / (2 * L["A"](u))
        dJ2 = L["J2"].derivative()
        if not L["ok"][0]:
            return None
        c0 = c(0.0)
        if c0 <= -1:                                  # E below H_ref everywhere on this line: no torus
            return None
        if c0 < 1:                                    # librating
            um = brentq(lambda u: c(u) + 1, 0.0, L["umax"]) if c(L["umax"]) < -1 else None
            if um is None:
                return None
            t = (XG + 1) * np.pi / 4                  # u = um sin t, t in [0, pi/2]
            u = um * np.sin(t)
            f = (np.pi - np.arccos(np.clip(c(u), -1, 1))) * dJ2(u) * um * np.cos(t)
            return "lib", 2 / (3 * np.pi) * (np.pi / 4) * (WG @ f), um
        # c(0) >= 1: E above the separatrix on this line -> circulating torus on the u > 0 side
        if c(L["umax"]) > -1:
            return None                               # torus leaves the grid (beyond u = 0.97)
        ulo = brentq(lambda u: c(u) - 1, 0.0, L["umax"])
        uhi = brentq(lambda u: c(u) + 1, ulo, L["umax"])
        t = (XG + 1) * np.pi / 2                      # u = ulo + (uhi-ulo)(1-cos t)/2
        u = ulo + (uhi - ulo) * (1 - np.cos(t)) / 2
        f = (1 - np.arccos(np.clip(c(u), -1, 1)) / np.pi) * dJ2(u) * (uhi - ulo) * np.sin(t) / 2
        return "circ", float(L["J2"](ulo)) + (np.pi / 2) * (WG @ f), (ulo, uhi)

    def torus(self, J1, dJ1=None, dE=None):
        E = self.E2
        a0 = self.action(J1, E)
        if a0 is None:
            return None
        dJ1 = dJ1 or 2e-5 * J1
        dE = dE or 2e-6
        vals = [self.action(J1 + s * dJ1, E) for s in (-1, 1)] + [self.action(J1, E + s * dE) for s in (-1, 1)]
        if any(v is None or v[0] != a0[0] for v in vals):
            return None
        dJdJ1 = (vals[1][1] - vals[0][1]) / (2 * dJ1)
        dJdE = (vals[3][1] - vals[2][1]) / (2 * dE)
        nu = 1 / dJdE
        Om1 = -dJdJ1 / dJdE
        if a0[0] == "lib":
            return dict(kind="lib", J1=J1, J=a0[1], area=2 * np.pi * a0[1], nu=nu, Om1=Om1,
                        rho=abs(nu) / Om1)
        return dict(kind="circ", J1=J1, J=a0[1], area=2 * np.pi * (J1 - a0[1]), nu=nu, Om1=Om1,
                    rho=abs(nu) / (Om1 + abs(nu)))

    def family(self, n=160):
        """All H_ref tori at energy E2, scanning J1."""
        g = self.g
        J1s = np.linspace(g.q["J1"].min(), g.q["J1"].max(), 4000)
        kinds = []
        for J1 in J1s:
            a = self.action(J1, self.E2)
            kinds.append(None if a is None else a[0])
        out = {}
        for kind in ("lib", "circ"):
            idx = [i for i, k in enumerate(kinds) if k == kind]
            if not idx:
                continue
            lo, hi = J1s[min(idx)], J1s[max(idx)]
            # refine the ends (separatrix / centre / loop end) with a denser scan
            sub = np.linspace(lo, hi, n)
            ts = [self.torus(J) for J in sub]
            out[kind] = [t for t in ts if t is not None]
        return out

    # ------------------------------------------------------------ averaged theory (no island)
    def averaged_loop(self, n=120):
        g = self.g
        res = []
        for u in np.linspace(0.05, 0.97, n):
            ET = g.ET_on(self.E2, u, 2)
            Om = g.freqs(ET, u, 2)
            J1, J2 = g.v("J1", ET, u), g.v("J2", ET, u)
            res.append((2 * np.pi * (J1 - J2), Om[1] / Om.sum(), u))
        return np.array(res)

    def section_area_total(self):
        g = self.g
        ET = g.ET_on(self.E2, 0.0, 2)
        return 2 * np.pi * g.v("J1", ET, 0.0)


# ------------------------------------------------------------------ HH measurements
def birkhoff_rho(ang):
    """Weighted Birkhoff average of angle increments (super-convergent)."""
    d = np.diff(np.unwrap(ang))
    t = (np.arange(len(d)) + 0.5) / len(d)
    w = np.exp(-1 / (t * (1 - t)))
    return (w @ d) / w.sum() / (2 * np.pi)


def polygon_area(y, p, yc, pc):
    o = np.argsort(np.arctan2(p - pc, y - yc))
    y, p = y[o], p[o]
    return 0.5 * abs(np.dot(y, np.roll(p, -1)) - np.dot(p, np.roll(y, -1)))


def hh_measure(E, n_ray=70, t_run=4000.0):
    fam = np.loadtxt(ROOT / "results" / "periodic_families_hh.txt")
    f = lambda k, c: float(np.interp(E, fam[fam[:, 0] == k][:, 1], fam[fam[:, 0] == k][:, c]))
    yc = f(0, 2)                                  # loop orbit (on p_y = 0)
    ys, ps_ = f(2, 2), abs(f(2, 3))               # stable triple (island centres at (ys, +-ps))
    centres = {"loop": (yc, 0.0), "isl+": (ys, ps_), "isl-": (ys, -ps_)}
    pts = []
    rng = np.random.default_rng(1)
    for name, (y0, p0) in centres.items():
        if name == "isl-":
            continue                              # mirror of isl+
        for th in np.linspace(0, 2 * np.pi, 12, endpoint=False) + rng.uniform(0, 0.3):
            rs = np.linspace(0, 1.2, 6001)
            y, p = y0 + rs * np.cos(th), p0 + rs * np.sin(th)
            ok = 2 * (E - phi_hh(0.0, y)) - p * p > 0
            rmax = rs[np.argmin(ok)] if not ok.all() else rs[-1]
            for r in np.linspace(0.01 * rmax, 0.98 * rmax, n_ray):
                yy, pp = y0 + r * np.cos(th), p0 + r * np.sin(th)
                pts.append([0.0, yy, np.sqrt(2 * (E - phi_hh(0.0, yy)) - pp * pp), pp])
    w0 = np.array(pts)
    fastint.R_ESCAPE = 2.0
    r = fastint.run(w0, t_run, pot="hh", tangent=True, record_sos=True)
    k, t, y, py = r["sos"]
    o = np.lexsort((t, k)); k, y, py = k[o], y[o], py[o]
    rows = []
    for i in range(len(w0)):
        s = k == i
        if s.sum() < 200 or not (r["sali_min"][i] > 1e-6):
            continue
        yi, pi = y[s], py[s]
        best = None
        for name, (y0, p0) in centres.items():
            wind = np.unwrap(np.arctan2(pi - p0, yi - y0))
            if abs(wind[-1] - wind[0]) / (2 * np.pi * len(wind)) > 0.004:   # encloses this centre
                if best is None or name == "loop":
                    best = name
                if name != "loop":
                    best = name
        if best is None:
            continue
        y0, p0 = centres[best]
        rho = abs(birkhoff_rho(np.arctan2(pi - p0, yi - y0)))
        rows.append((0 if best == "loop" else 1, rho, polygon_area(yi, pi, y0, p0), yi[0], pi[0]))
    total = 2 * brentq_area(E)
    return np.array(rows), total


def brentq_area(E):
    """Half the allowed section area (p_y > 0) at energy E."""
    y0 = brentq(lambda y: phi_hh(0.0, y) - E, -1.5, 0.0)
    y1 = brentq(lambda y: phi_hh(0.0, y) - E, 0.0, 1.0)
    yy = np.linspace(y0, y1, 20001)
    return np.trapezoid(np.sqrt(np.clip(2 * (E - phi_hh(0.0, yy)), 0, None)), yy)


# ------------------------------------------------------------------ main
def build(E):
    rows_all = pickle.loads((ROOT / "results" / ("structural_rows_k7.pkl" if K7 else "structural_rows.pkl")).read_bytes())
    rs = sorted([o for o in rows_all if abs(o["E"] - E) < 1e-4 and o["rows"] is not None], key=lambda r: r["E_T"])
    if K7:
        rs = [dict(r, rows=[dict(t, h=t["h7"]) for t in r["rows"]]) for r in rs]
    _, a, kap = FIT[round(E, 5)][:3]
    E2 = E / kap
    ref = ResonantReference(rs, E2)
    fam = ref.family()
    avg = ref.averaged_loop()
    sc = np.sqrt(kap) / a
    out = dict(E=E, a=a, kap=kap, total_member=ref.section_area_total() * sc, avg_area=avg[:, 0] * sc,
               avg_rho=avg[:, 1])
    for kind, ts in fam.items():
        out[f"{kind}_area"] = np.array([t["area"] for t in ts]) * sc
        out[f"{kind}_rho"] = np.array([t["rho"] for t in ts])
        out[f"{kind}_J1"] = np.array([t["J1"] for t in ts])
    return out


def main():
    for E in ENERGIES:
        tag = f"{E:.4f}"
        out = build(E)
        np.savez(ROOT / "results" / f"resonant_reference{SUF}_E{tag}.npz", **out)
        print(f"E={E:.4f}: H_ref tori  lib {len(out.get('lib_rho', []))}  circ {len(out.get('circ_rho', []))}; "
              f"island centre rho = {out['lib_rho'][np.argmin(out['lib_area'])]:.4f}, "
              f"max island area = {out['lib_area'].max():.4f}; total section area member {out['total_member']:.4f}",
              flush=True)
        f = ROOT / "results" / f"hh_rho_area_E{tag}.npz"
        if not f.exists():
            rows, total = hh_measure(E)
            np.savez(f, rows=rows, total=total)
        d = np.load(f)
        print(f"          HH: {len(d['rows'])} regular orbits, total section area {float(d['total']):.4f}", flush=True)
    summary()
    plot()


def summary():
    """rms of (H_ref - HH) rotation number over HH tori with 10-80% of H_ref's separatrix area (near-rational,
    i.e. chain-locked, HH orbits excluded), loop side and island."""
    from fractions import Fraction
    lines = []
    for E in ENERGIES:
        tag = f"{E:.4f}"
        R = np.load(ROOT / "results" / f"resonant_reference{SUF}_E{tag}.npz")
        H = np.load(ROOT / "results" / f"hh_rho_area_E{tag}.npz")["rows"]
        out = f"E={E:.4f}:"
        for kind, code in (("circ", 0), ("lib", 1)):
            if f"{kind}_area" not in R:
                continue
            pa, pr = R[f"{kind}_area"], R[f"{kind}_rho"]
            o = np.argsort(pa); pa, pr = pa[o], pr[o]
            h = H[H[:, 0] == code]
            h = h[[abs(Fraction(x).limit_denominator(40) - x) > 1e-4 for x in h[:, 1]]]
            h = h[(h[:, 2] > 0.1 * pa.max()) & (h[:, 2] < 0.8 * pa.max())]
            err = np.interp(h[:, 2], pa, pr) - h[:, 1]
            out += (f"  {'loop' if code == 0 else 'island'}: separatrix area {pa.max():.4f}, "
                    f"rho rms {np.sqrt(np.mean(err ** 2)):.4f} median {np.median(err):+.4f} (n={len(err)})")
        print(out, flush=True); lines.append(out)
    (ROOT / "results" / f"resonant_reference{SUF}.txt").write_text(chr(10).join(lines) + chr(10))


def plot():
    ps.use()
    fig, ax = plt.subplots(2, len(ENERGIES), figsize=(5.6 * len(ENERGIES), 9.4), layout="constrained")
    fam = np.loadtxt(ROOT / "results" / "periodic_families_hh.txt")
    for j, E in enumerate(ENERGIES):
        tag = f"{E:.4f}"
        R = np.load(ROOT / "results" / f"resonant_reference{SUF}_E{tag}.npz")
        H = np.load(ROOT / "results" / f"hh_rho_area_E{tag}.npz")["rows"]
        Rs_hh = float(np.interp(E, fam[fam[:, 0] == 2][:, 1], fam[fam[:, 0] == 2][:, 5]))
        for i, (kind, lab, code) in enumerate((("circ", "loop side", 0), ("lib", "inside the triple-orbit island", 1))):
            a = ax[i, j]
            h = H[H[:, 0] == code]
            if code == 1:      # large curves on the ccw-loop side also wind around the island centre: not island orbits
                h = h[h[:, 2] < 2 * R["lib_area"].max()]
            elif "circ_area" in R:   # drop chain-locked orbits far outside the loop region (polygon area is not a torus area)
                h = h[h[:, 2] < 1.5 * R["circ_area"].max()]
            a.plot(h[:, 2], h[:, 1], ".", color="0.35", ms=3, label="HH regular orbits (numerical)")
            if f"{kind}_area" in R:
                o = np.argsort(R[f"{kind}_area"])
                a.plot(R[f"{kind}_area"][o], R[f"{kind}_rho"][o], "-", color="#00441b", lw=2,
                       label=r"$H_\mathrm{ref}$ (resonant, 2nd order)")
            if kind == "circ":
                a.plot(R["avg_area"], R["avg_rho"], "--", color="C1", lw=1.5,
                       label=r"$\bar H$ = member + $h_0$ + $H_2$ (2nd-order PT, no island)")
                for q in (5, 6, 7, 8):
                    a.axhline(1 / q, color="0.8", lw=0.6, zorder=0)
            else:
                a.plot([0], [np.arccos(1 - 2 * Rs_hh) / (2 * np.pi)], "k*", ms=12,
                       label="HH stable triple orbit (numerical, from its residue)")
                for q in (3, 4, 5, 6, 7):
                    a.axhline(1 / q, color="0.8", lw=0.6, zorder=0)
            Elab = "1/12" if abs(E - 1 / 12) < 1e-9 else f"{E:g}"
            a.set(xlabel="enclosed section area (HH units)",
                  ylabel="rotation number ρ about the " + ("loop orbit" if code == 0 else "stable triple orbit"),
                  title=f"HH energy E = {Elab}: {lab}")
            if j == 0:
                a.legend(fontsize=8.5, loc="lower left")
    fig.suptitle("Rotation number vs enclosed section area: HH orbits against the integrable resonant reference "
                 r"$H_\mathrm{ref}$  (top: loop side; bottom: inside the triple-orbit island)", fontsize=12)
    fig.savefig(ps.figpath(f"resonant_reference{SUF}.png"))


if __name__ == "__main__":
    if "--plot" in sys.argv:
        summary()
        plot()
    else:
        main()

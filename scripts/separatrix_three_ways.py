"""The separatrix of HH's triple-orbit island three ways, at HH energy E = 0.105, on the section x = 0, p_x > 0.

  (a) HH (numerical): the stable and unstable manifolds of the unstable triple orbit, which make up the separatrix
      (results/islands_compare_manifolds.npz, from islands_compare.py), with the stable and unstable triple orbits.
  (b) Toda (zeroth order): the fitted Toda member's tori on HH's energy shell, i.e. each torus u at the Toda energy E_T(u)
      at which the second-order averaged Hamiltonian H_bar = E. The family runs smoothly from one loop orbit to the other;
      the torus u = 0 (all orbits periodic) is where HH has its separatrix, but Toda has no separatrix and no island.
  (c) H_ref = H_bar(J) + 2A(J) cos 3 theta_2 (second order): its separatrix, the level curve through its X point, and two of
      its tori (one librating inside the island, one circulating outside). H_ref's tori are curves in Toda's (theta, J);
      they are drawn by taking those as coordinates on phase space (the normal form, no generator; method_checks.md 6.2).
HH's separatrix is repeated faintly in (b) and (c) for comparison. Everything is converted to HH units (y = Y/a, p_y = sqrt(kappa) P_Y).

Writes figures/07_resonant_reference_and_layer/separatrix_three_ways.png; curves cached in results/separatrix_three_ways.pkl.
Usage: .venv/Scripts/python scripts/separatrix_three_ways.py        (a few minutes the first time)
"""
import pickle
import sys
from multiprocessing import Pool
from pathlib import Path

if "--k7" not in sys.argv:
    sys.argv.append("--k7")                 # resonances.py: k1 <= 7 harmonics (as in every second-order result)
import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from resonances import load_rows_file  # noqa: E402
from structural_toda import params  # noqa: E402
from torus_shape import torus_at, cross_theta1  # noqa: E402

E_HH = 0.105
CACHE = ROOT / "results" / "separatrix_three_ways.pkl"
TH2 = np.linspace(0, 2 * np.pi, 120, endpoint=False) + 1e-3


def section_points(task):
    """Section crossings (Y, P_Y) of one member torus at the given theta_2 values. task = (E_T, u, Om, OmI, theta2s)."""
    ET, u, Om, OmI, th2s = task
    try:
        T = torus_at(ET, u, Om, OmI)
    except (RuntimeError, ValueError, np.linalg.LinAlgError):
        return np.empty((0, 2))
    out = []
    for th2 in th2s:
        try:
            z = cross_theta1(lambda t: T.point([t, th2]))
            out.append(z[[1, 3]])
        except (RuntimeError, ValueError):
            pass
    return np.array(out).reshape(-1, 2)


def compute():
    from resonant_reference import ResonantReference
    a, kap, _ = params(E_HH)
    E2 = E_HH / kap                                                   # HH energy in member units
    rs = sorted([o for o in load_rows_file("structural_rows.pkl") if abs(o["E"] - E_HH) < 1e-4 and o["rows"]],
                key=lambda r: r["E_T"])
    ref = ResonantReference(rs, E2)
    g = ref.g

    def freqs(ET, u):
        return ([float(g.v("Om1", ET, u)), float(g.v("Om2", ET, u))],
                [float(g.v("OmI1", ET, u)), float(g.v("OmI2", ET, u))])

    def ET_on_line(J1, u):
        """Toda energy of the torus with actions (J1, J2(u)) on the line J1 = const (Newton in E_T)."""
        ET = 0.5 * (g.ET[0] + g.ET[-1])
        for _ in range(40):
            f = float(g.v("J1", ET, u)) - J1
            ET -= f / float(g.v("J1", ET, u, dE=1))
            if abs(f) < 1e-15:
                break
        return ET

    # (b) Toda tori on HH's energy shell (H_bar = E at second order), u = 0 is the resonant torus
    us_toda = [-0.8, -0.5, -0.25, -0.003, 0.003, 0.25, 0.5, 0.8]
    tasks = []
    for u in us_toda:
        ET = float(g.ET_on(E2, abs(u), 2))                           # H_bar is even in u (mirror symmetry)
        tasks.append((ET, u, *freqs(ET, u), TH2))

    # (c) H_ref level curves at fixed J1: c(u) = (E - H_bar)/(2A) = cos 3 theta_2. Separatrix: c(0) = 1 (X point at u = 0).
    def c_of(J1):
        us = np.linspace(0.0, 0.97, 400)
        ETs = np.array([ET_on_line(J1, u) for u in us])
        Hb = np.array([float(g.v("Hbar", e, u)) for e, u in zip(ETs, us)])
        A = np.array([float(g.v("A", e, u)) for e, u in zip(ETs, us)])
        return us, (E2 - Hb) / (2 * A)
    J1s = np.linspace(g.q["J1"].min() * 1.001, g.q["J1"].max() * 0.999, 200)
    c0 = np.array([c_of(J)[1][0] for J in J1s])
    J1_sep = brentq(lambda J: np.interp(J, J1s, c0 - 1) if J1s[0] <= J <= J1s[-1] else np.nan,
                    *J1s[np.nonzero(np.diff(np.sign(c0 - 1)))[0][0]:][:2])
    fam = ref.family(n=60)
    picks = {"separatrix": J1_sep}
    for kind, fr in (("lib", 0.5), ("circ", 0.7)):
        ts = fam[kind]; ar = np.array([t["area"] for t in ts])
        picks[kind] = ts[int(np.argmin(np.abs(ar - fr * ar.max())))]["J1"]
    href_tasks, labels = [], []
    for name, J1 in picks.items():
        us, c = c_of(J1)
        for th2 in TH2:
            cc = np.cos(3 * th2)
            # every u >= 0 with c(u) = cos 3 theta_2, and its mirror -u (H_ref is even in u)
            for i in np.nonzero(np.diff(np.sign(c - cc)))[0]:
                u = brentq(lambda x: np.interp(x, us, c) - cc, us[i], us[i + 1])
                for uu in {u, -u}:
                    if abs(uu) < 0.003:
                        uu = 0.003 * (1 if uu >= 0 else -1)
                    ET = ET_on_line(J1, abs(uu))
                    href_tasks.append((ET, uu, *freqs(ET, uu), [th2]))
                    labels.append(name)
    with Pool(14) as pool:
        toda = pool.map(section_points, tasks)
        href = pool.map(section_points, href_tasks, chunksize=4)
    s = np.array([1 / a, np.sqrt(kap)])                              # member (Y, P_Y) -> HH (y, p_y)
    out = dict(a=a, kap=kap, us_toda=us_toda, toda=[t * s for t in toda],
               href={n: np.vstack([h * s for h, l in zip(href, labels) if l == n and len(h)]) for n in picks})
    CACHE.write_bytes(pickle.dumps(out))
    return out


def hh_data():
    """HH: separatrix (manifold crossings, mirrored to give the stable manifold too), triple orbits, context section."""
    from todahh import fastint
    from todahh.potentials import phi_hh
    d = np.load(ROOT / "results" / "islands_compare_manifolds.npz")
    i = int(np.argmin(np.abs(d["E"] - E_HH)))
    P = d[f"pts_{i}"]
    P = np.vstack([P, P * np.array([1, -1])])                        # reversibility: p_y -> -p_y maps W^u onto W^s
    tab = np.loadtxt(ROOT / "results" / "periodic_families_hh.txt")
    orb = {}
    for fam, lab in ((1, "unstable"), (2, "stable")):
        f = tab[tab[:, 0] == fam]
        orb[lab] = (np.interp(E_HH, f[:, 1], f[:, 2]), np.interp(E_HH, f[:, 1], f[:, 3]))
    lo, hi = (brentq(lambda y: phi_hh(0, y) - E_HH, a, b) for a, b in ((-1, 0), (0, 1)))
    ys = np.linspace(lo, hi, 62)[1:-1]
    w0 = np.array([[0, y, np.sqrt(2 * (E_HH - phi_hh(0, y))), 0] for y in ys])
    k, t, y, py = fastint.run(w0, 1500.0, pot="hh", tangent=False, record_sos=True)["sos"]
    yb = np.linspace(lo, hi, 400); pb = np.sqrt(np.maximum(2 * (E_HH - phi_hh(0 * yb, yb)), 0))
    return P, orb, (y, py), (np.r_[yb, yb[::-1]], np.r_[pb, -pb[::-1]])


def plot(D):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from todahh import plotstyle as ps
    ps.use()
    P, orb, (by, bpy), (ey, epy) = hh_data()
    fig, ax = plt.subplots(1, 3, figsize=(17, 6.0), layout="constrained", sharex=True, sharey=True)
    for a in ax:
        a.plot(ey, epy, "k-", lw=0.8)
        a.set(xlabel=ps.SECTION_Y, xlim=(-0.45, 0.62), ylim=(-0.5, 0.5))
    ax[0].set_ylabel(ps.SECTION_PY)
    # (a) HH
    a = ax[0]
    a.plot(by, bpy, ".", color="0.8", ms=0.8, rasterized=True)
    a.plot(*P.T, ".", color="k", ms=0.6, rasterized=True)
    a.plot([], [], "k-", label="separatrix: manifolds of the unstable triple orbit")
    a.plot(orb["unstable"][0], orb["unstable"][1], "X", color="C3", ms=11, mec="k", label="unstable triple orbit (X point)")
    a.plot([orb["stable"][0]] * 2, [orb["stable"][1], -orb["stable"][1]], "o", color="C0", ms=8, mec="k",
           label="stable triple orbit (island centres)")
    a.set_title("(a) HH, numerical orbits\nthe triple-orbit island is bounded by a separatrix")
    a.legend(fontsize=8.5, loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=1)
    # faint HH separatrix as the reference in (b), (c)
    for a in ax[1:]:
        a.plot(*P.T, ".", color="C3", ms=0.4, alpha=0.25, rasterized=True)
    # (b) Toda
    a = ax[1]
    for u, C in zip(D["us_toda"], D["toda"]):
        res = abs(u) < 0.01
        if len(C):
            a.plot(*C.T, ".", ms=3.0 if res else 1.6, color="C2" if res else "C0", zorder=3 if res else 2)
    a.plot([], [], ".", color="C0", ms=6, label="Toda tori, u = ±0.25, ±0.5, ±0.8")
    a.plot([], [], ".", color="C2", ms=6, label="Toda torus u = 0 (every orbit periodic)")
    a.plot([], [], ".", color="C3", alpha=0.5, ms=6, label="HH separatrix, for comparison")
    a.set_title("(b) Toda (fitted member), on HH's energy shell\none family of tori, no separatrix, no island")
    a.legend(fontsize=8.5, loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=1)
    # (c) H_ref
    a = ax[2]
    sty = {"separatrix": ("C2", 3.0, "H_ref separatrix"), "lib": ("C1", 1.6, "H_ref torus inside the island"),
           "circ": ("C0", 1.6, "H_ref torus outside the island")}
    for n, (col, ms, lab) in sty.items():
        C = D["href"][n]
        a.plot(*C.T, ".", color=col, ms=ms, label=lab)
    a.plot([], [], ".", color="C3", alpha=0.5, ms=6, label="HH separatrix, for comparison")
    a.set_title("(c) H_ref = H̄(J) + 2A(J) cos 3θ₂ (2nd order)\nintegrable, with the separatrix built in")
    a.legend(fontsize=8.5, loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=1)
    fig.suptitle(f"The separatrix of the triple-orbit island, HH energy E = {E_HH}: HH vs Toda vs H_ref "
                 "(section x = 0, p_x > 0, HH units; black: edge of the allowed region)", fontsize=12)
    fig.savefig(ps.figpath("separatrix_three_ways.png"))


if __name__ == "__main__":
    D = pickle.loads(CACHE.read_bytes()) if CACHE.exists() and "--recompute" not in sys.argv else compute()
    plot(D)

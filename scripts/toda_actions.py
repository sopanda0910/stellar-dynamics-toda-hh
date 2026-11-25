"""Phase 2: Toda actions J(E, I), frequencies and section rotation numbers.

Every torus at energy E crosses the line p_y = 0 of the x=0 section (the
section curves are symmetric under p_y -> -p_y), so a 1D scan along that
line visits every torus. For each point we build the TodaTorus (period
lattice of the commuting H and I flows) and record I, J, Omega, Omega^I and
the section rotation number rho = Omega_slow / omega_x, where omega_x is the
rate of upward x=0 crossings (the dominant NAFF line of x + i p_x).

Toda has no separatrix here: all tori at energy E form one family running
from one loop orbit (I = +I_max) to the opposite-sense loop (I = -I_max).
The I = 0 torus is fully resonant (every orbit on it is periodic, the three
line orbits included): Omega_slow = 0 there, the 1:1 resonance. The lattice
basis is continued from torus to torus in I, so J(E, I) is smooth and
Omega_slow changes sign through I = 0.

Usage: python scripts/toda_actions.py [E1 E2 ...]   (builds tori: ~minutes per E on 14 cores)
       python scripts/toda_actions.py --plot        (replot from results/, seconds)
Writes results/toda_tori_E<E>.npz, figures/toda_actions.png
"""
import sys
from multiprocessing import Pool
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh.potentials import phi_toda, henon_integral  # noqa: E402
from todahh.toda_torus import torus_on_section, match_basis  # noqa: E402
from todahh.freq import naff  # noqa: E402
from todahh.orbits import integrate  # noqa: E402
from todahh import plotstyle as ps  # noqa: E402

ENERGIES = [0.05, 1 / 12, 0.105, 0.125, 0.145, 0.163]
N_SCAN = 160
FAMILIES = ("loop+", "loop-")   # sign of I = sense of circulation


def y_bounds(E):
    from scipy.optimize import brentq
    f = lambda y: phi_toda(0.0, y) - E
    return brentq(f, -2, 0), brentq(f, 0, 2)


def one_torus(args):
    E, y = args
    try:
        T = torus_on_section(E, y, 0.0)
        sol = integrate(T.z0, 600.0, pot="toda", n_out=12001, section=False)
        fr, am = naff(sol.y[0] + 1j * sol.y[2], sol.t[1] - sol.t[0], n_freq=1)
        return dict(y=y, I=T.I, J=T.J, Om=T.Omega, OmI=T.OmegaI, V=T.V, omx=abs(fr[0]), ok=True)
    except Exception as ex:  # degenerate tori (periodic orbits, separatrix)
        return dict(y=y, ok=False, err=str(ex))


def continue_bases(rows):
    """Re-express each torus in the basis continued from its neighbour in I
    (bases are only defined up to GL(2,Z)), starting from the I_max end."""
    idx = sorted(range(len(rows)), key=lambda i: -rows[i]["I"])
    if idx:
        for chain in [idx]:
            prev = rows[idx[0]]["V"]
            for i in chain:
                V = match_basis(rows[i]["V"], prev)
                M = np.round(np.linalg.solve(rows[i]["V"], V))
                r = rows[i]
                r["J"] = M.T @ r["J"]
                B = np.linalg.solve(M, np.column_stack([r["Om"], r["OmI"]]))
                r["Om"], r["OmI"], r["V"] = B[:, 0], B[:, 1], V
                prev = V
    return rows


def scan(E, pool):
    y0, y1 = y_bounds(E)
    ys = np.linspace(y0, y1, N_SCAN + 2)[1:-1]
    rows = [r for r in pool.map(one_torus, [(E, y) for y in ys]) if r["ok"]]
    rows = continue_bases(rows)
    fam = ["loop+" if r["I"] > 0 else "loop-" for r in rows]
    out = dict(E=E, y=np.array([r["y"] for r in rows]), I=np.array([r["I"] for r in rows]),
               J=np.array([r["J"] for r in rows]), Om=np.array([r["Om"] for r in rows]),
               OmI=np.array([r["OmI"] for r in rows]), V=np.array([r["V"] for r in rows]),
               omx=np.array([r["omx"] for r in rows]), family=np.array(fam))
    np.savez(ROOT / "results" / f"toda_tori_E{E:.5f}.npz", **out)
    print(f"E={E:.4f}: {len(rows)}/{N_SCAN} tori ok, I in [{out['I'].min():.4f}, {out['I'].max():.4f}]",
          flush=True)
    return out


def rho_of(d):
    """Signed section rotation number: slow frequency / upward-crossing frequency."""
    return d["Om"][:, 1] / d["omx"]


def plot(results):
    """Four panels, every energy overlaid (colour = E, see colourbar):
    (a) actions J1, J2 across the torus family, (b) fast frequency,
    (c) section rotation number, (d) how the scan line p_y = 0 visits the tori.
    The family coordinate is u = I / I_max(E), so different E share an axis."""
    ps.use()
    fig, ax = plt.subplots(2, 2, figsize=(13.5, 10), layout="constrained")
    (aJ, aW), (aR, aS) = ax
    qs = [8, 10, 12, 16, 20]
    for d in results:
        E = d["E"]
        col = ps.energy_color(E)
        o = np.argsort(d["I"])
        Imax = np.abs(d["I"]).max()
        u = d["I"][o] / Imax
        J, Om, rho = d["J"][o], d["Om"][o], rho_of(d)[o]
        aJ.plot(u, J[:, 0], "-", color=col, lw=1.6)
        aJ.plot(u, J[:, 1], "--", color=col, lw=1.4)
        aW.plot(u, Om[:, 0], "-", color=col, lw=1.6)
        aR.plot(u, rho, "-", color=col, lw=1.6)
        aS.plot(d["y"], d["I"] / Imax, ".", ms=3, color=col)
    ulab = ("u = I / I_max  = position across the torus family\n"
            "(u = −1: counter-clockwise loop orbit,  u = +1: clockwise loop orbit)")
    # (a) actions
    aJ.plot([], [], "k-", label="J₁  fast action (≈ E / ω, nearly constant)")
    aJ.plot([], [], "k--", label="J₂  slow action (0 at the ccw loop u = −1, = J₁ at the cw loop u = +1)")
    aJ.legend(loc="lower right")
    aJ.set(xlabel=ulab, ylabel="action  J = (1/2π) ∮ p·dq",
           title="(a) The two Toda actions across each energy surface")
    # (b) fast frequency
    aW.set(xlabel=ulab, ylabel="fast frequency  Ω₁ = ∂H/∂J₁",
           title="(b) Fast frequency (≈ 1 = harmonic limit; grows with E)")
    aW.text(0.97, 0.97, "basis continued smoothly from u = +1, so Ω₁ is not symmetric in u:\n"
            "at u → −1 the same lattice vector is the loop's 'fast + slow' combination",
            transform=aW.transAxes, fontsize=8, color="0.3", ha="right", va="top")
    # (c) rotation number
    for q in qs:
        for sgn in (-1, 1):
            aR.axhline(sgn / q, color="0.75", lw=0.6, ls=":", zorder=0)
            aR.text(1.005, sgn / q, f"{'−' if sgn < 0 else ''}1/{q}", fontsize=7, color="0.4",
                    va="center", transform=aR.get_yaxis_transform())
    aR.axhline(0, color="k", lw=0.6)
    aR.axvline(0, color="k", lw=0.6, ls=":")
    aR.annotate("I = 0: fully resonant torus\n(Ω₂ = 0, every orbit periodic;\n"
                "HH breaks it into the triple orbits)", xy=(0, 0), xytext=(-0.95, 0.06),
                fontsize=8, arrowprops=dict(arrowstyle="->", color="0.3"), color="0.2")
    aR.set(xlabel=ulab, ylabel="section rotation number  ρ = Ω₂ / ω_x",
           title="(c) Rotation number on the x = 0 section (dotted: ±1/q)")
    aR.text(0.97, 0.03, "ω_x = rate of upward x = 0 crossings (NAFF of x + i p_x)\n"
            "|ρ| ≤ 0.13 ⇒ Toda's own resonances are only 1/q with q ≳ 8",
            transform=aR.transAxes, fontsize=8, va="bottom", ha="right", color="0.3")
    # (d) scan geometry
    aS.set(xlabel="y on the line p_y = 0 of the section x = 0, p_x > 0\n(each dot = one torus built through that point)",
           ylabel="u = I / I_max of that torus",
           title="(d) Where the tori were launched: the scan visits most tori twice")
    aS.text(0.97, 0.04, "max / min of I along the line\n= the two loop orbits (centres of the nested curves)",
            transform=aS.transAxes, fontsize=8, color="0.3", ha="right")
    Es = [d["E"] for d in results]
    ps.energy_colorbar(fig, ax.ravel().tolist(), lo=0.02, label="energy E  (line colour)")
    fig.suptitle("Toda tori from the period lattice of the H and I flows: actions and frequencies "
                 "across each energy surface\n(energies E = " + ", ".join(f"{E:.3f}" for E in Es)
                 + ";  Toda has no separatrix here — one family of tori from loop to loop)",
                 fontsize=11)
    fig.savefig(ROOT / "figures" / "toda_actions.png")


def main():
    args = sys.argv[1:]
    if args == ["--plot"]:   # replot from the saved scans
        results = [dict(np.load(ROOT / "results" / f"toda_tori_E{E:.5f}.npz")) for E in ENERGIES]
        for d in results:
            d["E"] = float(d["E"])
    else:
        energies = [float(a) for a in args] or ENERGIES
        with Pool(14) as pool:
            results = [scan(E, pool) for E in energies]
    plot(results)


if __name__ == "__main__":
    main()

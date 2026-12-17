"""Chirikov's criterion in action: HH's tori between the 1/5 and 1/8 chains being destroyed as the energy rises.

The same set of numerically integrated HH orbits at six energies across the breakup, E = 0.105 ... 0.125, gives two figures.
  torus_mapping__breakup_sections.png  the section x = 0, p_x > 0 at each energy, every orbit classified as
      * a surviving torus round the loop orbit (coloured by its rotation number rho),
      * an orbit locked in an island chain (rho rational with small denominator; orange), or
      * chaotic (SALI < 1e-6 by t_run; black).
  torus_mapping__breakup_rho.png  rho against enclosed section area for the regular orbits, with the island chains predicted
      by torus mapping as bands: light, the maximum full width W used in s; dark, the angle-averaged width (2/pi)W, the area the
      islands take from the tori (both centred on the mapped resonant torus; torus_mapping_scan.pkl), and the
      gaps where HH has no torus (chaotic or locked orbits have no single enclosed area, so they are not plotted). As E rises the two bands widen and the tori between them disappear.
Orbits are launched on p_y = 0 between the left edge of the section and the loop orbit, so they cross every loop-side torus.
The theory at E = 0.1175 (not in the scan) is interpolated linearly between 0.115 and 0.120.

Usage: .venv/Scripts/python scripts/chirikov_sequence.py   (orbits cached in results/chirikov_sequence.pkl; --recompute)
"""
import pickle
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from todahh import fastint, plotstyle as ps  # noqa: E402
from todahh.potentials import phi_hh  # noqa: E402
from resonant_reference import birkhoff_rho, polygon_area  # noqa: E402

ENERGIES = (0.105, 0.110, 0.115, 0.1175, 0.120, 0.125)
CACHE = ROOT / "results" / "chirikov_sequence.pkl"
N_ORB, T_RUN = 220, 3000.0


def loop_centre(E):
    fam = np.loadtxt(ROOT / "results" / "periodic_families_hh.txt")
    f = fam[fam[:, 0] == 0]                                   # family 0: the loop orbit, on p_y = 0
    return float(np.interp(E, f[:, 1], f[:, 2]))


def classify(E):
    """Integrate N_ORB orbits and classify each one: 'torus', 'locked' or 'chaotic', with rho and enclosed area."""
    yc = loop_centre(E)
    ylo = brentq(lambda y: phi_hh(0, y) - E, -1, 0)
    ys = np.linspace(ylo, yc, N_ORB + 2)[1:-1]
    w0 = np.array([[0, y, np.sqrt(2 * (E - phi_hh(0, y))), 0] for y in ys])
    fastint.R_ESCAPE = 2.0
    r = fastint.run(w0, T_RUN, pot="hh", tangent=True, record_sos=True)
    k, t, y, py = r["sos"]
    o = np.lexsort((t, k)); k, y, py = k[o], y[o], py[o]
    orbits = []
    for i in range(N_ORB):
        s = k == i
        Y, P = y[s], py[s]
        if s.sum() < 100:
            continue
        rec = dict(y=Y, py=P, y0=ys[i])
        ang = np.unwrap(np.arctan2(P, Y - yc))
        encircles = abs(ang[-1] - ang[0]) / (2 * np.pi * len(Y)) > 0.004
        if not r["sali_min"][i] > 1e-6:
            rec["kind"] = "chaotic"
        elif not encircles:
            rec["kind"] = "other"                             # regular but not round the loop orbit (e.g. triple island)
        else:
            rho = abs(birkhoff_rho(np.arctan2(P, Y - yc)))
            locked = abs(Fraction(rho).limit_denominator(60) - rho) < 2e-5
            rec.update(kind="locked" if locked else "torus", rho=rho,
                       area=np.nan if locked else polygon_area(Y, P, yc, 0.0))
        orbits.append(rec)
    return dict(E=E, yc=yc, orbits=orbits)


def theory(E):
    """(area of the resonant torus, full width W) of the 1/5 and 1/8 chains from torus mapping; linear in E between scan points."""
    D = pickle.loads((ROOT / "results" / "torus_mapping_scan.pkl").read_bytes())
    Es = np.array(sorted(D))
    out = {}
    for ch in ("1/5", "1/8"):
        out[ch] = tuple(float(np.interp(E, Es, [D[e][ch][key] for e in Es])) for key in ("A_c", "W"))
    out["s"] = float(np.interp(E, Es, [D[e]["s"] for e in Es]))
    out["interpolated"] = not np.any(np.isclose(Es, E))
    return out


def plot(data):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize
    ps.use()
    norm = Normalize(0.10, 0.25)
    cmap = plt.get_cmap("viridis")

    # ---- figure 1: sections
    fig, ax = plt.subplots(2, 3, figsize=(16, 9.6), layout="constrained", sharex=True, sharey=True)
    for a, d in zip(ax.ravel(), data):
        E = d["E"]
        for o in d["orbits"]:
            if o["kind"] == "chaotic":
                a.plot(o["y"], o["py"], ",", color="k", alpha=0.35, rasterized=True)
        for o in d["orbits"]:
            if o["kind"] == "torus":
                a.plot(o["y"], o["py"], ".", ms=0.7, color=cmap(norm(o["rho"])), rasterized=True)
            elif o["kind"] == "locked":
                a.plot(o["y"], o["py"], ".", ms=1.2, color="C1", rasterized=True)
        sep = sum(o["kind"] == "torus" and 1 / 8 < o["rho"] < 1 / 5 for o in d["orbits"])
        a.set_title(f"HH energy E = {E}:  {sep} tori between the 1/5 and 1/8 chains")
        a.set(xlim=(-0.35, 0.65), ylim=(-0.42, 0.42))
    for a in ax[1]:
        a.set_xlabel(ps.SECTION_Y)
    for a in ax[:, 0]:
        a.set_ylabel(ps.SECTION_PY)
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    cb = fig.colorbar(sm, ax=ax, shrink=0.6)
    cb.set_label("rotation number ρ of a surviving torus\n(1/8 = 0.125, 1/5 = 0.2)")
    for v in (1 / 8, 1 / 5):
        cb.ax.axhline(v, color="w", lw=1.5)
    ax[0, 0].plot([], [], ".", color="C1", ms=8, label="orbit locked in an island chain")
    ax[0, 0].plot([], [], ".", color="k", ms=8, label="chaotic orbit (SALI)")
    ax[0, 0].legend(fontsize=8.5, loc="lower right")
    fig.suptitle("HH's tori between the 1/5 and 1/8 chains break up as E rises (numerical orbits, section x = 0, p_x > 0; "
                 f"{N_ORB} orbits per energy launched on p_y = 0 left of the loop orbit)", fontsize=12)
    fig.savefig(ps.figpath("torus_mapping__breakup_sections.png"))

    # ---- figure 2: rho against area, with the torus-mapping islands
    fig, ax = plt.subplots(2, 3, figsize=(16, 9.2), layout="constrained", sharex=True, sharey=True)
    for a, d in zip(ax.ravel(), data):
        E = d["E"]; th = theory(E)
        tor = [o for o in d["orbits"] if o["kind"] == "torus"]
        A = np.array([o["area"] for o in tor]); R = np.array([o["rho"] for o in tor])
        for ch, col, y in (("1/5", "C0", 0.2), ("1/8", "C3", 0.125)):
            Ac, W = th[ch]
            # light: the islands' maximum full width W (what Chirikov's s uses); dark: the angle-averaged width (2/pi) W,
            # the area the islands take from the tori, which is the gap expected in HH's tori (DERIVATIONS section 7)
            a.axvspan(Ac - W / 2, Ac + W / 2, color=col, alpha=0.15,
                      label=f"{ch} chain: maximum width W (used in s)" if a is ax[0, 0] else None)
            a.axvspan(Ac - W / np.pi, Ac + W / np.pi, color=col, alpha=0.35,
                      label=f"{ch} chain: area width (2/π)W" if a is ax[0, 0] else None)
            a.axhline(y, color=col, lw=0.8, ls=":")
        a.plot(A, R, ".", color="k", ms=3, label="surviving HH torus (numerical)" if a is ax[0, 0] else None)
        note = " (theory interpolated)" if th["interpolated"] else ""
        sep = sum(1 / 8 < r < 1 / 5 for r in R)
        a.text(0.97, 0.05, f"{sep} HH tori with 1/8 < ρ < 1/5", transform=a.transAxes, ha="right", fontsize=10,
               bbox=dict(fc="w", ec="0.7"))
        a.set_title(f"HH energy E = {E}:  s(1/5, 1/8) = {th['s']:.2f}{note}")
        a.set(xlim=(0.0, 0.30), ylim=(0.05, 0.30))
    for a in ax[1]:
        a.set_xlabel("section area enclosed about the loop orbit (HH units)")
    for a in ax[:, 0]:
        a.set_ylabel("rotation number ρ about the loop orbit")
    ax[0, 0].legend(fontsize=8.5, loc="upper right")
    fig.suptitle("Chirikov's criterion in action: the two predicted island bands widen, and HH's tori between them disappear "
                 "(dotted: ρ = 1/5 and 1/8)", fontsize=12)
    fig.savefig(ps.figpath("torus_mapping__breakup_rho.png"))


if __name__ == "__main__":
    if CACHE.exists() and "--recompute" not in sys.argv:
        data = pickle.loads(CACHE.read_bytes())
    else:
        data = [classify(E) for E in ENERGIES]
        CACHE.write_bytes(pickle.dumps(data))
    plot(data)

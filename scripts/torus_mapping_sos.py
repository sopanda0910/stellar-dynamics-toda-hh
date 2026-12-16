"""Mapped tori drawn on HH's own surface of section: do they thread the 1/5 and 1/8 island chains?

For HH energies E = 0.105 (tori separate the chains) and 0.120 (none is left), the section x = 0, p_x > 0 of numerically
integrated HH orbits is plotted with the section curves of the two mapped resonant tori J'_res. The actions J'_res and the
point transformations are those of scripts/torus_mapping_scan.py; only the final fit on J'_res is repeated here.

Curves are cached in results/torus_mapping_sos_curves.pkl.
Writes figures/10_torus_mapping/torus_mapping__sos.png.   Usage: .venv/Scripts/python scripts/torus_mapping_sos.py
"""
import pickle
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
import point_transform as ptm  # noqa: E402
import torus_mapping as tm  # noqa: E402
import torus_mapping_scan as sc  # noqa: E402
from todahh import fastint, plotstyle as ps  # noqa: E402
from todahh.potentials import phi_hh  # noqa: E402

ENERGIES = (0.105, 0.120)
CACHE = ROOT / "results" / "torus_mapping_sos_curves.pkl"


def mapped_curve(E, name, r):
    """Section curve (y, p_y) in HH units of the mapped resonant torus of chain `name`; r is its scan result."""
    sc.configure(E)
    H0, G0 = tm.H_t, tm.gradH_t
    d = np.load(ROOT / "results" / f"torus_mapping_toy_{name.replace('/', '-')}_E{E:.4f}.npz")
    toy = tm.Toy(d["A"], d["S"], d["Z"])
    c = r.get("pt")
    if c is not None:                                   # fold the point transformation into the fitted Hamiltonian
        tm.H_t, tm.gradH_t = ptm.pt_hamiltonian(np.asarray(c), H0)
    Z = tm.fit_torus(toy, r["Jres"], tm.mode_set(sc.CH[name]["K"], r.get("n1", 14), 24))["Z"]
    tm.H_t, tm.gradH_t = H0, G0
    P = tm.section_curve(Z if c is None else ptm.transform(Z, c))
    o = np.argsort(np.arctan2(*(P - P.mean(0)).T[::-1]))            # order the points round the curve
    return np.vstack([P[o], P[o[:1]]]) * np.array([1 / tm.A_M, np.sqrt(tm.KAP)])      # member -> HH units


def hh_section(E, n=70, t_run=2500.0):
    """Section points of n HH orbits launched on p_y = 0 across the allowed range of y."""
    lo, hi = brentq(lambda y: phi_hh(0, y) - E, -1, 0), brentq(lambda y: phi_hh(0, y) - E, 0, 1)
    ys = np.linspace(lo, hi, n + 2)[1:-1]
    w0 = np.array([[0, y, np.sqrt(2 * (E - phi_hh(0, y))), 0] for y in ys])
    return fastint.run(w0, t_run, pot="hh", tangent=False, record_sos=True)["sos"], (lo, hi)


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    D = pickle.loads((ROOT / "results" / "torus_mapping_scan.pkl").read_bytes())
    if CACHE.exists():
        C = pickle.loads(CACHE.read_bytes())
    else:
        C = {(E, name): mapped_curve(E, name, D[E][name]) for E in ENERGIES for name in ("1/5", "1/8")}
        CACHE.write_bytes(pickle.dumps(C))
    ps.use()
    fig, ax = plt.subplots(1, 2, figsize=(14, 6.6), layout="constrained")
    for a, E in zip(ax, ENERGIES):
        (k, t, y, py), (lo, hi) = hh_section(E)
        a.plot(y, py, ".", color="0.45", ms=1.1, rasterized=True, label="HH orbits (numerical)")
        yb = np.linspace(lo, hi, 400); pb = np.sqrt(np.maximum(2 * (E - phi_hh(0 * yb, yb)), 0))
        a.plot(np.r_[yb, yb[::-1]], np.r_[pb, -pb[::-1]], "k-", lw=1)
        for name, col in (("1/5", "C0"), ("1/8", "C3")):
            a.plot(*C[(E, name)].T, "-", color=col, lw=1.8, label=f"mapped resonant torus, {name} chain")
        a.set(xlabel=ps.SECTION_Y, ylabel=ps.SECTION_PY, title=f"HH energy E = {E:.3f},  s(1/5, 1/8) = {D[E]['s']:.2f}")
        a.legend(fontsize=9, loc="upper right", markerscale=8)
    fig.suptitle("Mapped resonant tori on HH's surface of section (black: edge of the allowed region)", fontsize=12)
    fig.savefig(ps.figpath("torus_mapping__sos.png"))


if __name__ == "__main__":
    main()

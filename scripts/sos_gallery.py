"""Toda and Henon-Heiles surfaces of section side by side over a range of energies (teaching figure; the layout
follows the collaborator's sos_energies.png, docs/sections/collaborator_comparison.md section 4).

Both systems are integrated numerically (Yoshida-4, todahh.fastint, dt = 0.02, t = 1500) at the SAME energy E:
H_Toda = E in the left column, H_HH = E in the right column. Orbits are launched on the line p_y = 0 of the
section x = 0, p_x > 0 (y spanning the allowed interval) and on the line y = y_mid (p_y spanning it); each orbit
gets its own colour. Toda is integrable, so every orbit traces a curve; in HH the scattered points are chaotic
orbits.

Writes figures/01_hh_phase_space/sos_gallery__{low,high}.png
Usage: python scripts/sos_gallery.py      (~1 min)
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh import fastint  # noqa: E402
from todahh import plotstyle as ps  # noqa: E402
from todahh.potentials import phi_hh, phi_toda  # noqa: E402

GROUPS = {"low": [0.01, 0.05, 1 / 12, 0.105], "high": [0.125, 0.145, 0.163]}
LABEL = {1 / 12: "1/12"}


def turning(E, phi):
    """Ends of the allowed interval on x = 0 (HH: phi(0, y) has its maximum 1/6 at y = 1, so bracket below it)."""
    return brentq(lambda y: phi(0.0, y) - E, -2.0, 0.0), brentq(lambda y: phi(0.0, y) - E, 0.0, 1.0)


def launches(E, phi, n_line=22, n_cross=12):
    lo, hi = turning(E, phi)
    pts = []
    for y in np.linspace(lo, hi, n_line + 2)[1:-1]:
        pts.append((y, 0.0))
    ym = 0.5 * (lo + hi)
    pm = np.sqrt(max(2 * (E - phi(0.0, ym)), 0.0))
    for p in np.linspace(-pm, pm, n_cross + 2)[1:-1]:
        if abs(p) > 0.05 * pm:
            pts.append((ym, p))
    w0 = [[0.0, y, np.sqrt(2 * (E - phi(0.0, y)) - p * p), p] for y, p in pts if 2 * (E - phi(0.0, y)) - p * p > 0]
    return np.array(w0)


def section(E, pot, phi, t_end=1500.0):
    w0 = launches(E, phi)
    fastint.R_ESCAPE = 3.0
    r = fastint.run(w0, t_end, pot=pot, tangent=False, record_sos=True, dt=0.02)
    return r["sos"], len(w0)


def plot(group):
    ps.use()
    Es = GROUPS[group]
    fig, ax = plt.subplots(len(Es), 2, figsize=(9.2, 3.5 * len(Es)), layout="constrained")
    for i, E in enumerate(Es):
        for j, (pot, phi, name) in enumerate((("toda", phi_toda, "Toda (integrable)"), ("hh", phi_hh, "Hénon–Heiles"))):
            (k, t, y, py), n = section(E, pot, phi)
            a = ax[i, j]
            cols = plt.get_cmap("turbo")(np.linspace(0.05, 0.95, n))
            a.scatter(y, py, s=0.4, c=cols[k.astype(int)], lw=0, rasterized=True)
            yy = np.linspace(*turning(E, phi), 2001)
            pz = np.sqrt(np.clip(2 * (E - phi(0.0, yy)), 0, None))
            a.plot(yy, pz, "k-", lw=0.6); a.plot(yy, -pz, "k-", lw=0.6)
            a.set_title(f"{name}, E = {LABEL.get(E, E)}", fontsize=10)
            a.set_xlabel(ps.SECTION_Y if i == len(Es) - 1 else "")
            a.set_ylabel(ps.SECTION_PY if j == 0 else "")
    fig.suptitle("Surfaces of section, Toda vs Hénon–Heiles at the same energy E (numerical orbits, "
                 "section x = 0, p_x > 0;\none colour per orbit; black: boundary of the allowed region)", fontsize=10.5)
    fig.savefig(ps.figpath(f"sos_gallery__{group}.png"))
    plt.close(fig)


if __name__ == "__main__":
    for g in GROUPS:
        plot(g)
        print("wrote", g, flush=True)

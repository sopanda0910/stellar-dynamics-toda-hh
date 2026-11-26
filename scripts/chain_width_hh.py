"""Width of HH's 1/5 loop chain, measured through the island centres.

The earlier measure (scripts/loop_chains.py) used the line p_y = 0, which
passes through the chain's X points, where the islands have zero width. Here
orbits are launched along rays from the loop orbit's section point
(y_c, 0) at N_ANG angles; the rotation number about (y_c, 0) is measured for
each. Orbits inside a chain island have rho = 1/5 exactly -> a plateau on
the ray. The widest plateau over the angles is (close to) the ray through an
island centre (O point); its length Delta_r times the slope |d rho/dr| of the
surrounding tori gives the chain width in rotation-number units,
    Delta_rho = |d rho / dr| * Delta_r ,
which is how the theory's width is defined (action width x twist).

Writes results/chain_width_hh.txt
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh import fastint  # noqa: E402
from todahh.potentials import phi_hh  # noqa: E402

ENERGIES = [0.10, 0.105, 0.11, 0.115, 0.12, 0.125]
N_ANG, N_R, T_RUN, TOL = 36, 140, 5000.0, 3e-4
Q = 5


def rays(E, yc):
    """Points on rays from (yc, 0) up to 97% of the allowed region (scaled p_y)."""
    pts, meta = [], []
    for ia, th in enumerate(np.linspace(0, 2 * np.pi, N_ANG, endpoint=False)):
        # allowed extent along the ray
        rs = np.linspace(0.0, 1.0, 4001)
        y = yc + rs * np.cos(th); p = rs * np.sin(th)
        ok = 2 * (E - phi_hh(0.0, y)) - p * p > 0
        rmax = rs[np.argmin(ok)] if not ok.all() else rs[-1]
        for r in np.linspace(0.15 * rmax, 0.97 * rmax, N_R):
            yy, pp = yc + r * np.cos(th), r * np.sin(th)
            pts.append([0.0, yy, np.sqrt(2 * (E - phi_hh(0.0, yy)) - pp * pp), pp])
            meta.append((ia, th, r))
    return np.array(pts), np.array(meta)


def rotation(E, w0, yc):
    fastint.R_ESCAPE = 2.0
    r = fastint.run(w0, T_RUN, pot="hh", tangent=True, record_sos=True)
    k, t, y, py = r["sos"]
    o = np.lexsort((t, k))
    k, y, py = k[o], y[o], py[o]
    ang = np.arctan2(py, y - yc)
    rho = np.full(len(w0), np.nan)
    for i in range(len(w0)):
        a = np.unwrap(ang[k == i])
        if len(a) > 100 and np.isfinite(r["sali_min"][i]) and r["sali_min"][i] > 1e-6:
            rho[i] = abs(a[-1] - a[0]) / (2 * np.pi * (len(a) - 1))
    return rho


def main():
    fam = np.loadtxt(ROOT / "results" / "periodic_families_hh.txt")
    loop = fam[fam[:, 0] == 0]
    rows = []
    for E in ENERGIES:
        yc = float(np.interp(E, loop[:, 1], loop[:, 2]))
        w0, meta = rays(E, yc)
        rho = rotation(E, w0, yc)
        best = (0.0, None)
        for ia in range(N_ANG):
            s = meta[:, 0] == ia
            r, q = meta[s, 2], rho[s]
            pl = np.abs(q - 1 / Q) < TOL
            if pl.sum() < 2:
                continue
            idx = np.nonzero(pl)[0]
            # longest contiguous plateau
            runs = np.split(idx, np.nonzero(np.diff(idx) > 1)[0] + 1)
            run = max(runs, key=len)
            if len(run) < 2:
                continue
            dr = r[run[-1]] - r[run[0]] + (r[1] - r[0])
            # slope of rho(r) of regular tori just outside the plateau (both sides)
            lo, hi = r[run[0]] - 4 * dr, r[run[-1]] + 4 * dr
            sel = (r > lo) & (r < hi) & ~pl & np.isfinite(q)
            if sel.sum() < 6:
                continue
            slope = abs(np.polyfit(r[sel], q[sel], 1)[0])
            if dr > best[0]:
                best = (dr, (meta[s][0, 1], slope, dr * slope, len(run)))
        if best[1] is None:
            print(f"E={E:.4f}: no 1/5 plateau found"); rows.append((E, np.nan, np.nan, np.nan, np.nan)); continue
        th, slope, drho, n = best[1]
        rows.append((E, np.degrees(th), best[0], slope, drho))
        print(f"E={E:.4f}: widest 1/5 plateau on ray {np.degrees(th):.0f} deg: Delta_r = {best[0]:.4f} ({n} orbits), "
              f"|drho/dr| = {slope:.3f} -> chain width Delta_rho = {drho:.2e}", flush=True)
    np.savetxt(ROOT / "results" / "chain_width_hh.txt", np.array(rows), fmt="%.6g",
               header="E ray_angle_deg plateau_length_r slope_drho_dr chain_width_rho")


if __name__ == "__main__":
    main()

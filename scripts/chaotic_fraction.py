"""Predict how much of HH's section survives as loop islands (and hence how much
can be chaotic) from the structural member's first-order resonances.

A 1D 'chaotic band between zones' estimate of the chaotic area fails here: the
triple-orbit resonance is so wide (half-width 40-60% of the rotation-number
range) that the thin 1/8, 1/11 chains lie inside it. What the overlap model
does predict cleanly is where tori survive: beyond the outer edge of the
resonance cluster attached to the triple island lie the loop islands.

Area on the section. For a Toda torus u (fast/slow basis) the section curve
around the cw loop orbit encloses area 2 pi (J1 - J2), and the whole section is
2 pi J1(u = 0) (checked numerically to 0.1%). By the u -> -u symmetry the tori
with |u'| < u cover the fraction
    f(u) = 1 - 2 (J1(u) - J2(u)) / J1(0)
of the section (computed along the energy surface of each reference).

Chaotic band (Chirikov). Resonance zones (centre rho_k, half-width w_k in
rotation number; scripts/chirikov_overlap.py) are sorted in rho. Starting from
the triple-orbit island (0,3) at rho = 0, neighbouring zones whose overlap
s = (w_i + w_j)/(rho_j - rho_i) >= s_c are chained; the chaotic band runs from
the edge of the triple island (rho = w_03) to the outer edge of the last chained
zone (rho_j + w_j, capped at rho_loop). Its area fraction f(u_out) - f(u_in) is
the prediction; zero when the triple island overlaps nothing. Island interiors
inside the band are counted as chaotic (an upper-bound tendency), the triple
island interior as regular.

Thresholds s_c = 1 (Chirikov) and 2/3 (the usual empirical value); compared with
HH's measured chaotic fraction (SALI, t = 3000).

Writes results/chaotic_fraction.txt, figures/06_structural_member/chaotic_fraction.png
Usage: python scripts/chaotic_fraction.py --k7 [--plot]   (--plot: redraw from the saved table)
"""
import pickle
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from resonances import analyse, load_rows_file, SUF7# noqa: E402
from chirikov_overlap import zones  # noqa: E402
from chirikov_dense import ENERGIES_D, OLD, fit_member  # noqa: E402
from second_order import rows_of  # noqa: E402
from todahh import plotstyle as ps  # noqa: E402


def cluster_edge(a, s_c):
    """Outer edge (in rho) of the resonance cluster attached to the triple island:
    zones (k1 != 0) sorted in rho are added while each overlaps the cluster's current
    outermost zone with s >= s_c, or already lies inside the cluster. Returns
    (rho_edge, f(u) machinery: rho array, f array, rho_loop)."""
    us, Ob, J = a["us"], a["Ob"], a["J"]
    pos = us >= 0
    rho = (Ob[:, 1] / Ob.sum(1))[pos]
    J1, J2 = J[pos, 0], J[pos, 1]
    f = 1 - 2 * (J1 - J2) / float(np.interp(0.0, us, J[:, 0]))
    z, rl = zones(a)
    z03 = [q for q in z if tuple(int(v) for v in q[2]) == (0, 3)]
    if not z03:
        return np.nan, rho, f, rl
    edge, last_r, last_w = z03[0][1], 0.0, z03[0][1]
    for r, w, k, *_ in [q for q in z if int(q[2][0]) != 0]:
        if r - w <= edge or (w + last_w) / (r - last_r) >= s_c:
            edge = max(edge, min(r + w, rl))
            last_r, last_w = r, w
        else:
            break
    return edge, rho, f, rl


def predicted_loop_area(a, s_c):
    """Area fraction of tori beyond the cluster edge: the surviving loop-island region."""
    edge, rho, f, rl = cluster_edge(a, s_c)
    o = np.argsort(rho)
    return 1 - float(np.interp(edge, rho[o], f[o])), edge


HH_LOOP_E = [0.115, 0.125, 0.135, 0.145]   # at 0.105 the sea is too thin to separate the islands (classification unreliable)


def hh_loop_areas():
    """Measured area fraction of HH's loop islands (loop + time-reversed partner,
    incl. their period-2 pairs), classified as in scripts/sticky_attribution.py."""
    from sticky_attribution import analyse as sa
    fam = np.loadtxt(ROOT / "results" / "periodic_families_hh.txt")
    out = {}
    for E in HH_LOOP_E:
        r = sa(E, fam)["row"]
        out[E] = r[5] + r[6]
    return out


def main():
    struct_old = load_rows_file("structural_rows.pkl")
    dense = load_rows_file("dense_rows.pkl")
    toda = load_rows_file("resonance_rows.pkl")
    hh = hh_loop_areas()
    rows = []
    for E in ENERGIES_D:
        k = round(E, 5)
        kap = OLD[k][2] if k in OLD else fit_member(E)[1]
        rs = ([o for o in struct_old if abs(o["E"] - k) < 1e-4 and o["rows"] is not None] if k in OLD else
              [o for o in dense if o["key"][0] == k and o["rows"] is not None])
        a = analyse(k / kap, sorted(rs, key=lambda r: r["E_T"]))
        L1, e1 = predicted_loop_area(a, 1.0)
        L23, e23 = predicted_loop_area(a, 2 / 3)
        hh_loop = min((hh[e] for e in hh if abs(e - E) < 1e-4), default=np.nan)
        tl = [np.nan, np.nan]
        if any(abs(E - e) < 1e-4 for e in (1 / 12, 0.105, 0.125, 0.145)):
            at = analyse(E, rows_of(min((0.03, 0.05, 1 / 12, 0.105, 0.125, 0.145), key=lambda e: abs(e - E)), toda))
            tl = [predicted_loop_area(at, 1.0)[0], predicted_loop_area(at, 2 / 3)[0]]
        rows.append([E, hh_loop, L1, L23, e1, e23, *tl])
        print(f"E={E:.4f}: HH loop-island area {hh_loop:.3f} | structural predicted {L1:.3f} (s_c=1, edge rho {e1:.3f}), "
              f"{L23:.3f} (s_c=2/3, edge {e23:.3f}) | Toda {tl[0]:.3f} / {tl[1]:.3f}", flush=True)
    R = np.array(rows)
    np.savetxt(ROOT / "results" / f"chaotic_fraction{SUF7}.txt", R, fmt="%.5g",
               header="E HH_loop_island_area struct_pred_sc1 struct_pred_sc23 edge_rho_sc1 edge_rho_sc23 toda_pred_sc1 toda_pred_sc23")
    plot(R, None)


def plot(R, reg=None):
    ps.use()
    fig, ax = plt.subplots(figsize=(8.5, 5.4), layout="constrained")
    m = np.isfinite(R[:, 1])
    ax.plot(R[m, 0], R[m, 1], "ko-", lw=2, ms=8, label="HH loop islands, both senses (numerical orbits)")
    ax.plot(R[:, 0], R[:, 2], "*--", color="C2", ms=10, lw=2, label="structural member, 1st-order PT, s_c = 1")
    ax.plot(R[:, 0], R[:, 3], "*:", color="C2", ms=8, lw=1.6, label="structural member, 1st-order PT, s_c = 2/3")
    t = np.isfinite(R[:, 6])
    ax.plot(R[t, 0], R[t, 6], "s--", color="C3", label="plain Toda, 1st-order PT, s_c = 1")
    ax.plot(R[t, 0], R[t, 7], "s:", color="C3", lw=1.6, label="plain Toda, 1st-order PT, s_c = 2/3")
    ax.set(xlabel="HH energy E", ylabel="fraction of the section area (x = 0, p_x > 0)", xlim=(0.08, 0.152),
           ylim=(0, 0.75), title="Area of the section left in loop-orbit islands, vs HH energy E")
    ax.legend(fontsize=8.5, loc="lower left")
    fig.savefig(ps.figpath(f"chaotic_fraction{SUF7}.png"))


if __name__ == "__main__":
    if "--plot" in sys.argv:          # redraw from results/chaotic_fraction{_k7}.txt
        plot(np.loadtxt(ROOT / "results" / f"chaotic_fraction{SUF7}.txt"))
    else:
        main()

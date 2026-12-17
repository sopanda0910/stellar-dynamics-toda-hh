"""Does resonance overlap predict HH's chaos? Chaos measured from numerically integrated HH orbits, against the overlap
parameter s predicted by theory with no HH orbit input.

  (a) Tori surviving between the 1/5 and 1/8 chains (400 launches; results/torus_mapping_breakup.txt) against
      s(1/5, 1/8) from torus mapping (results/torus_mapping_scan.pkl; linear in E between the scan energies).
  (b) Local chaotic fraction of the zone between the two chains against the same s. The zone is the stretch of the line
      p_y = 0, left of the loop orbit, between the 1/8 chain's island centre and the 1/5 chain's X point (HH's own periodic
      orbits, followed in energy: results/hh_chain_continuation_1-{5,8}.pkl). 120 orbits per energy, SALI to t = 3000.
  (c) Chaotic fraction of the whole section (results/regular_fraction_hh.txt, SALI, t = 3000) against first-order
      overlap parameters of the fitted Toda member over E = 1/12 ... 0.15 (results/chirikov_dense_k7.txt):
      s_main (triple-orbit island and 1/5 chain) and s_max (largest over all neighbouring resonance pairs).
Writes figures/10_torus_mapping/torus_mapping__overlap_vs_chaos.png; zone data cached in results/overlap_vs_chaos.pkl.
Usage: .venv/Scripts/python scripts/overlap_vs_chaos.py [--recompute]
"""
import pickle
import re
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh import fastint, plotstyle as ps  # noqa: E402
from todahh.potentials import phi_hh, force_hh  # noqa: E402

ENERGIES = np.round(np.arange(0.105, 0.12501, 0.00125), 6)
CACHE = ROOT / "results" / "overlap_vs_chaos.pkl"
N_ZONE, T_RUN = 120, 3000.0


def loop_centre(E):
    fam = np.loadtxt(ROOT / "results" / "periodic_families_hh.txt")
    f = fam[fam[:, 0] == 0]
    return float(np.interp(E, f[:, 1], f[:, 2]))


def orbit_points(z, q, E):
    """The q section points (y, p_y) of the periodic orbit through section point z at HH energy E."""
    def rhs(t, w):
        fx, fy = force_hh(w[0], w[1])
        return [w[2], w[3], fx, fy]
    ev = lambda t, w: w[0]
    ev.direction = 1
    w0 = [0, z[0], np.sqrt(2 * (E - phi_hh(0, z[0])) - z[1] ** 2), z[1]]
    s = solve_ivp(rhs, (0, 200 * q), w0, method="DOP853", rtol=1e-11, atol=1e-12, events=ev)
    return s.y_events[0][s.t_events[0] > 1e-6][:q][:, [1, 3]]


def zone_edges(E):
    """y on p_y = 0 (left of the loop orbit) of the 1/8 chain's island centre and of the 1/5 chain's X point."""
    yc = loop_centre(E)
    out = []
    for chain, kind, q in (("1-8", "elliptic", 8), ("1-5", "hyperbolic", 5)):
        R = pickle.loads((ROOT / "results" / f"hh_chain_continuation_{chain}.pkl").read_bytes())[kind]
        Ek = min(R, key=lambda e: abs(e - E))
        P = orbit_points(R[Ek]["z"], q, E)
        left = P[P[:, 0] < yc]
        out.append(left[np.argmin(np.abs(left[:, 1])), 0])   # the point on (or nearest to) p_y = 0
    return tuple(out)


def local_fraction(E):
    y8, y5 = zone_edges(E)
    ys = np.linspace(y8, y5, N_ZONE + 2)[1:-1]
    w0 = np.array([[0, y, np.sqrt(2 * (E - phi_hh(0, y))), 0] for y in ys])
    fastint.R_ESCAPE = 2.0
    r = fastint.run(w0, T_RUN, pot="hh", tangent=True)
    return dict(E=E, y8=y8, y5=y5, chaotic=float(np.mean(~(r["sali_min"] > 1e-6))))


def s_torus_mapping(E):
    D = pickle.loads((ROOT / "results" / "torus_mapping_scan.pkl").read_bytes())
    Es = np.array(sorted(D))
    return float(np.interp(E, Es, [D[e]["s"] for e in Es]))


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    if CACHE.exists() and "--recompute" not in sys.argv:
        Z = pickle.loads(CACHE.read_bytes())
    else:
        Z = [local_fraction(E) for E in ENERGIES]
        CACHE.write_bytes(pickle.dumps(Z))
        for z in Z:
            print(f"E={z['E']:.5f}: zone y in ({z['y8']:+.4f}, {z['y5']:+.4f}), chaotic fraction {z['chaotic']:.3f}", flush=True)
    B = [(float(m.group(1)), int(m.group(2))) for m in
         re.finditer(r"E=([\d.]+): .*?: +(\d+)", (ROOT / "results" / "torus_mapping_breakup.txt").read_text())]
    reg = np.loadtxt(ROOT / "results" / "regular_fraction_hh.txt")
    dense = np.loadtxt(ROOT / "results" / "chirikov_dense_k7.txt")
    ps.use()
    norm = plt.Normalize(0.08, 0.15)
    cmap = plt.get_cmap("viridis")
    fig, ax = plt.subplots(1, 3, figsize=(17, 5.4), layout="constrained")

    def thresholds(a):
        for v, lab in ((2 / 3, "2/3"), (1, "1")):
            a.axvline(v, color="0.4", ls="--", lw=0.9)
            a.text(v, 1.0, f" s = {lab}", transform=a.get_xaxis_transform(), va="top", fontsize=9, color="0.3")

    a = ax[0]
    s = [s_torus_mapping(E) for E, n in B]
    a.scatter(s, [n for E, n in B], c=[cmap(norm(E)) for E, n in B], s=60, edgecolor="k", zorder=3)
    a.plot(s, [n for E, n in B], "-", color="0.6", lw=1, zorder=2)
    thresholds(a)
    a.set(xlabel="s(1/5, 1/8) from torus mapping", ylabel="HH tori with 1/8 < ρ < 1/5 (of 400 orbits)",
          title="(a) Surviving tori between the two chains")
    a = ax[1]
    s = [s_torus_mapping(z["E"]) for z in Z]
    a.scatter(s, [z["chaotic"] for z in Z], c=[cmap(norm(z["E"])) for z in Z], s=60, edgecolor="k", zorder=3)
    a.plot(s, [z["chaotic"] for z in Z], "-", color="0.6", lw=1, zorder=2)
    thresholds(a)
    a.set(xlabel="s(1/5, 1/8) from torus mapping", ylabel="chaotic fraction of the zone between the chains",
          ylim=(0, 1), title="(b) Chaos between the two chains")
    a = ax[2]
    chaos = 1 - np.interp(dense[:, 0], reg[:, 0], reg[:, 1])
    for col_s, mk, lab in ((5, "o", "s_main: triple-orbit island + 1/5"), (4, "s", "s_max: largest over all pairs")):
        a.scatter(dense[:, col_s], chaos, c=[cmap(norm(E)) for E in dense[:, 0]], marker=mk, s=60, edgecolor="k",
                  zorder=3, label=lab)
        a.plot(dense[:, col_s], chaos, "-", color="0.75", lw=1, zorder=2)
    thresholds(a)
    a.set(xlabel="overlap parameter s (1st-order PT about fitted Toda)", ylabel="chaotic fraction of the whole section",
          ylim=(0, 1), title="(c) Chaos of the whole section")
    a.legend(fontsize=9, loc="lower right")
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax, shrink=0.8)
    cb.set_label("HH energy E")
    fig.suptitle("Chaos in HH (numerical orbits, SALI) against the predicted overlap of its resonances "
                 "(section x = 0, p_x > 0)", fontsize=12)
    fig.savefig(ps.figpath("torus_mapping__overlap_vs_chaos.png"))


if __name__ == "__main__":
    main()

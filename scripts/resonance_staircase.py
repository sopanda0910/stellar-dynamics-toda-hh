"""The resonance staircase: every island chain predicted by theory as an interval in enclosed area, against HH's own tori.

Coordinates: enclosed section area A (HH units) about the centre of each side (the loop orbit, or the stable triple orbit
inside the triple-orbit island) and the rotation number rho about that centre. Both are invariants, so theory and HH are
compared with no coordinate map.

  HH (numerical): regular tori as points rho(A) (results/hh_rho_area_E<E>.npz; grey: unlocked tori, orange: orbits locked in
      chains). Chaotic orbits have no single area and leave gaps.
  Theory (no HH input):
    * H_ref's rho(A) (resonant reference, second order about the fitted Toda; green line), ending at H_ref's separatrix.
    * every chain p/q found by perturbation theory about H_ref, at second order (results/second_order_layer_k7_E<E>.pkl),
      as a horizontal bar at rho = p/q spanning its full island width [A - dA, A + dA] (primary harmonic). Blue: isolated;
      red: in the cluster of overlapping chains that reaches the separatrix (Chirikov's 2/3 rule, chaotic_layer.layer_edge).
      Chains p/q with p >= 2 (e.g. 2/13) are drawn as thinner bars; the 2/3 rule uses only the p = 1 sequence.
    * E = 0.125, island side: this is the uncalibrated H_ref, whose island interior is off at this energy (README section 3;
      the calibrated reference puts the edge at 0.0158 against HH's 0.0218).
    * shaded: the predicted chaotic layer, from the 2/3-rule edge to the separatrix.
    * loop side, E = 0.105 and 0.125: the 1/5, 2/13 and 1/8 chains from torus mapping (resonance_overlap_E<E>.pkl) as
      outlined bars, an independent, non-perturbative check of the same widths.
  Dotted: HH's last regular torus on each side (chaotic_layer.hh_edge).
Writes figures/07_resonant_reference_and_layer/resonance_staircase.png.
Usage: .venv/Scripts/python scripts/resonance_staircase.py
"""
import pickle
import sys
from fractions import Fraction
from pathlib import Path

if "--k7" not in sys.argv:
    sys.argv.append("--k7")
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from chaotic_layer import layer_edge, hh_edge  # noqa: E402
from second_order_layer import primaries  # noqa: E402

ENERGIES = (0.0833, 0.105, 0.125)
SIDES = (("circ", 0, "loop side: tori round the loop orbit", "about the loop orbit"),
         ("lib", 1, "island side: tori inside the triple-orbit island", "about the stable triple orbit"))


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from todahh import plotstyle as ps
    ps.use()
    fig, ax = plt.subplots(len(ENERGIES), 2, figsize=(15, 4.6 * len(ENERGIES)), layout="constrained",
                           gridspec_kw=dict(width_ratios=[1.6, 1]))
    for row, E in zip(ax, ENERGIES):
        L = pickle.loads((ROOT / "results" / f"second_order_layer_k7_E{E:.4f}.pkl").read_bytes())
        H = np.load(ROOT / "results" / f"hh_rho_area_E{E:.4f}.npz")["rows"]
        f_tm = ROOT / "results" / f"resonance_overlap_E{E:.4f}.pkl"
        TM = pickle.loads(f_tm.read_bytes()) if f_tm.exists() else None
        for a, (kind, code, title, about) in zip(row, SIDES):
            R = L[kind]
            prim = [c for c in primaries(R["ch"], "dA") if c["mn"][0] == 1]
            edge, _ = layer_edge(prim, R["A_sx"], 2 / 3)
            # HH tori
            h = H[H[:, 0] == code]
            h = h[h[:, 2] < 1.3 * R["A_sx"]]
            locked = np.array([abs(Fraction(x).limit_denominator(60) - x) < 2e-5 for x in h[:, 1]])
            a.plot(h[~locked, 2], h[~locked, 1], ".", color="0.45", ms=3, zorder=3, label="HH regular tori (numerical)")
            a.plot(h[locked, 2], h[locked, 1], ".", color="C1", ms=3, zorder=3, label="HH orbits locked in chains")
            e_hh, _, _ = hh_edge(h, 2 * R["A_sx"] if kind == "lib" else 1.5 * R["A_sx"])
            # theory
            a.axvspan(edge, R["A_sx"], color="#d6303a", alpha=0.12, lw=0, label="predicted chaotic layer (2/3 rule)")
            a.plot(R["area"], R["rho"], "-", color="C2", lw=1.2, label="H_ref (resonant reference, 2nd order)")
            for c in prim:
                col = "#d6303a" if c["A"] + c["dA"] > edge else "C0"
                a.plot([c["A"] - c["dA"], c["A"] + c["dA"]], [c["p"] / c["q"]] * 2, "-", color=col, lw=4,
                       solid_capstyle="butt", alpha=0.85, zorder=2)
                if (c["dA"] > 0.004 * R["A_sx"] / 0.25 or c["p"] / c["q"] > 0.1) and c["A"] + c["dA"] < 0.95 * R["A_sx"]:
                    a.text(c["A"] + c["dA"], c["p"] / c["q"], f" {c['p']}/{c['q']}", va="center", fontsize=8, color=col)
            # chains with p >= 2 (e.g. 2/13 between 1/5 and 1/8): not used by the 2/3 rule, drawn thinner
            for c in R["ch"]:
                # skip chains whose islands reach the separatrix: there second-order theory is not valid
                if c["p"] >= 2 and c["dA"] > 0.002 * R["A_sx"] / 0.25 and c["A"] + c["dA"] < 0.97 * R["A_sx"]:
                    col = "#d6303a" if c["A"] + c["dA"] > edge else "C0"
                    a.plot([c["A"] - c["dA"], c["A"] + c["dA"]], [c["p"] / c["q"]] * 2, "-", color=col, lw=2,
                           solid_capstyle="butt", alpha=0.85, zorder=2)
                    if c["A"] + c["dA"] < 0.9 * R["A_sx"]:
                        a.text(c["A"] + c["dA"], c["p"] / c["q"], f" {c['p']}/{c['q']}", va="center", fontsize=7.5, color=col)
            if TM is not None and kind == "circ":
                for name, r in TM.items():
                    p, q = map(int, name.split("/"))
                    a.add_patch(plt.Rectangle((r["A_c"] - r["W"] / 2, p / q - 0.006), r["W"], 0.012, fill=False,
                                              ec="k", lw=1.0, zorder=4))
                a.plot([], [], "s", mfc="none", mec="k", ms=10, label="1/5, 2/13, 1/8 from torus mapping")
            a.axvline(R["A_sx"], color="k", lw=1.2)
            a.axvline(e_hh, color="k", ls=":", lw=1.5, label="HH's last regular torus (numerical)")
            a.plot([], [], "-", color="C0", lw=4, label="chain: full island width, isolated (PT about H_ref)")
            a.plot([], [], "-", color="#d6303a", lw=4, label="chain: overlapping its neighbours")
            a.plot([], [], "-", color="0.4", lw=2, label="thin bar: chain p/q with p ≥ 2 (not in the 2/3 rule)")
            a.set(xlim=(0, 1.04 * R["A_sx"]), ylim=(0, 1.08 * np.nanmax(R["rho"])),
                  xlabel="enclosed section area (HH units)", ylabel=f"rotation number ρ {about}",
                  title=f"HH energy E = {E}: {title}")
        handles, labels = row[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncol=4, fontsize=9)     # below the panels: no data covered
    fig.suptitle("The resonance staircase: island chains from perturbation theory about Toda (bars) against HH's own tori "
                 "(points). Where the chains overlap, HH has no tori.", fontsize=12.5)
    fig.savefig(ps.figpath("resonance_staircase.png"))


if __name__ == "__main__":
    main()

"""Phase 3 summary figure: how well does 'HH = Toda + Delta' at first order
predict the HH surface of section?

 (a) width of the triple-orbit island (K = (0,3)) along y = 0:
     HH separatrix vs pendulum (max width) vs pendulum with phase
 (b) rotation number about the loop orbit: HH (from the residue of the loop
     orbit, Phase 1) vs bare Toda frequencies vs Toda + dh_0/dJ
 (c) position of the X point (unstable triple orbit): HH vs Toda (0th order)

Reads results/islands_phase.txt, results/islands_compare.txt,
results/resonances_E*.npz, results/periodic_families_hh.txt.
Writes figures/03_first_order_toda/phase3_summary.png
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from resonances import ENERGIES  # noqa: E402
from todahh import plotstyle as ps  # noqa: E402


def loop_rho():
    tab = np.loadtxt(ROOT / "results" / "periodic_families_hh.txt")
    loop = tab[tab[:, 0] == 0]
    out = []
    for E in ENERGIES:
        d = np.load(ROOT / "results" / f"resonances_E{E:.5f}.npz")
        u = d["us"]; sel = u > 0.9

        def rho(Om):
            r = Om[:, 1] / (Om[:, 0] + Om[:, 1])
            return np.polyval(np.polyfit(u[sel], r[sel], 2), 1.0)
        R = np.interp(E, loop[:, 1], loop[:, 5])
        out.append((E, np.arccos(1 - 2 * R) / (2 * np.pi), rho(d["Om"]), rho(d["Ob"])))
    return np.array(out)


def main():
    ps.use()
    P = np.loadtxt(ROOT / "results" / "islands_phase.txt")
    C = np.loadtxt(ROOT / "results" / "islands_compare.txt")
    L = loop_rho()
    fig, ax = plt.subplots(1, 3, figsize=(17, 5.8), layout="constrained")
    a = ax[0]
    a.plot(P[:, 0], P[:, 2] - P[:, 1], "ko-", label="HH (numerical): separatrix of the X point")
    a.plot(P[:, 0], P[:, 4] - P[:, 3], "x--", color="C1", mew=2, ms=8,
           label="1st-order PT: pendulum, maximum width")
    a.plot(P[:, 0], P[:, 6] - P[:, 5], "^--", color="C3", label="1st-order PT: pendulum with resonance phase")
    a.axvline(0.135, color="0.6", ls=":", lw=1, label="HH stable triple orbit turns unstable")
    a.set(xlabel="HH energy E", ylabel="island width Δp_y on the line y = 0 of the section",
          title="(a) Width of the triple-orbit island, K = (0,3)")
    a.legend(loc="upper left", fontsize=8)
    b = ax[1]
    b.plot(L[:, 0], L[:, 1], "ko-", label="HH periodic orbit (numerical): ρ from the loop residue")
    b.plot(L[:, 0], L[:, 2], "s:", color="C0", label="0th order (Toda): Ω")
    b.plot(L[:, 0], L[:, 3], "^--", color="C3", label=r"1st-order PT: $\bar\Omega = \Omega + \partial h_0/\partial J$")
    b.set(xlabel="HH energy E", ylabel="rotation number ρ about the loop orbit (turns per crossing)",
          title="(b) Rotation number about the loop orbit")
    b.legend(loc="upper left", fontsize=8)
    c = ax[2]
    c.plot(C[:, 0], C[:, 6], "ko-", label="HH periodic orbit (numerical): unstable triple")
    c.plot(C[:, 0], C[:, 7], "P:", color="C3", mec="k", mew=0.5, ms=8,
           label="0th order (Toda): torus I = 0 on p_y = 0")
    c.set(xlabel="HH energy E", ylabel="y of the X point on the line p_y = 0 of the section",
          title="(c) Position of the X point (unstable triple orbit)")
    c.legend(loc="lower left", fontsize=8)
    fig.suptitle("First-order Toda perturbation theory vs HH on the section x = 0, p_x > 0: "
                 "island width (a), loop rotation number (b), X-point position (c)", fontsize=12)
    fig.savefig(ps.figpath("phase3_summary.png"))
    np.savetxt(ROOT / "results" / "loop_rotation.txt", L, fmt="%.5f",
               header="E rho_HH rho_Toda rho_Toda+h0")


if __name__ == "__main__":
    main()

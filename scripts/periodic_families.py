"""Item 1: follow every HH period-1 orbit found at E=1/12 up towards E=1/6 and
down to E=0.02, and plot the Greene residue and period vs E (a bifurcation diagram).

Question: how does the stability of each family of period-1 orbits change with
energy — where do island centres turn unstable (and so where do the islands
around them break up)?

Method: scan_periodic at E=1/12 (grid seeds + Newton), keep one representative
per symmetry class (orbits related by the 3-fold symmetry or by reversing the
sense of rotation have identical T and R), then natural-parameter continuation
(continue_family) in 40 steps up to E = 1/6 - 0.001 and 20 steps down to E = 0.02.

Families (numbering fixed by the seeding order; same in the results table):
  0  loop orbit            (y > 0 crossing, p_y = 0)
  1  unstable triple       (y < 0 crossing, p_y = 0; curved orbit across the y-axis)
  2  stable triple         (y = 0, p_y < 0; straight line orbit through the origin)

Usage
  python scripts/periodic_families.py            plot from results/periodic_families_hh.txt
  python scripts/periodic_families.py --compute  recompute the table (~10-20 min), then plot
Writes figures/01_hh_phase_space/periodic_families_hh.png and results/periodic_families_hh.txt
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh import plotstyle as ps  # noqa: E402

E0 = 1 / 12
Es_up = np.linspace(E0, 1 / 6 - 1e-3, 41)[1:]
Es_down = np.linspace(E0, 0.02, 21)[1:]
TABLE = ROOT / "results" / "periodic_families_hh.txt"

FAMILY = {  # name, colour, line style, marker
    0: ("loop orbit", "tab:blue", "-", "o"),
    1: ("unstable triple (curved orbits)", "tab:red", "--", "x"),
    2: ("stable triple (straight line orbits)", "tab:green", "-", "s"),
}


def compute():
    from todahh.periodic import scan_periodic, continue_family
    seeds = scan_periodic(E0, "hh", n=1, grid=15, threshold=0.03, max_seeds=25)
    # one representative per symmetry class: group by (rounded period, residue)
    reps = {}
    for po in seeds:
        reps.setdefault((round(po.T, 4), round(po.residue, 4)), po)
    rows = []
    for k, po in enumerate(reps.values()):
        down = continue_family(po, Es_down)[::-1]
        up = continue_family(po, Es_up, verbose=True)
        fam = down[:-1] + up
        print(f"family {k}: T(1/12)={po.T:.3f}, E from {fam[0].E:.4f} to {fam[-1].E:.4f}, "
              f"R from {fam[0].residue:.3f} to {fam[-1].residue:.3f}")
        rows += [(k, p.E, p.z[0], p.z[1], p.T, p.residue) for p in fam]
    np.savetxt(TABLE, np.array(rows),
               header="family E y py T residue", fmt="%d %.6f %.9f %.9f %.9f %.6f")


def crossings(E, R, level):
    """Energies where R(E) crosses `level` (linear interpolation)."""
    s = np.sign(R - level)
    i = np.nonzero(s[:-1] * s[1:] < 0)[0]
    return E[i] + (level - R[i]) * (E[i + 1] - E[i]) / (R[i + 1] - R[i])


def plot():
    tab = np.loadtxt(TABLE)
    ps.use()
    fig, ax = plt.subplots(1, 2, figsize=(13, 5.2))
    for k, (name, c, ls, mk) in FAMILY.items():
        f = tab[tab[:, 0] == k]
        E, R, T = f[:, 1], f[:, 5], f[:, 4]
        ax[0].plot(E, R, ls=ls, marker=mk, ms=3.5, color=c, lw=1.4, label=name)
        ax[1].plot(E, T, ls=ls, marker=mk, ms=3.5, color=c, lw=1.4, label=name)
        for lev in (0.0, 1.0):
            for Ec in crossings(E, R, lev):
                if Ec > 0.03:
                    print(f"{name}: R crosses {lev:g} at E = {Ec:.4f}")
    # stability bands
    a = ax[0]
    a.axhspan(0, 1, color="tab:green", alpha=0.08, zorder=0)
    a.axhline(0, color="k", lw=0.7); a.axhline(1, color="k", lw=0.7)
    a.text(0.022, 0.5, "0 < R < 1: stable (elliptic)\nsurrounded by a regular island",
           fontsize=8.5, va="center", color="darkgreen")
    a.text(0.022, 1.12, "R > 1: unstable, reflection-hyperbolic\n(R crosses 1 ⇒ period-doubling)",
           fontsize=8.5, va="bottom")
    a.text(0.022, -0.12, "R < 0: unstable, hyperbolic\n(X-point of an island chain)",
           fontsize=8.5, va="top")
    # transitions worth pointing at (energies read off the table)
    f0 = tab[tab[:, 0] == 0]; f2 = tab[tab[:, 0] == 2]
    E_loop = crossings(f0[:, 1], f0[:, 5], 1.0)[0]
    E_tr = crossings(f2[:, 1], f2[:, 5], 1.0)
    a.annotate(f"loop: R = 1 at E ≈ {E_loop:.3f}", xy=(E_loop, 1.0), xytext=(0.112, 1.42),
               fontsize=8.5, color="tab:blue", arrowprops=dict(arrowstyle="->", color="tab:blue"))
    a.annotate(f"stable triple: R > 1 for\n{E_tr[0]:.3f} < E < {E_tr[1]:.3f}",
               xy=(0.1445, 1.139), xytext=(0.118, 0.13), fontsize=8.5, color="darkgreen",
               arrowprops=dict(arrowstyle="->", color="darkgreen"))
    a.set_ylim(-1.45, 1.6)
    a.set_ylabel("Greene residue R = (2 − Tr M)/4\n(M = 2×2 monodromy of the section map)")
    a.set_title("Stability: Greene residue of each period-1 family")
    a.legend(loc="lower left", fontsize=8.5)

    b = ax[1]
    b.axhline(2 * np.pi, color="0.4", lw=0.8, ls=":")
    b.text(0.088, 2 * np.pi + 0.04, "T = 2π: small-oscillation period (E → 0 limit)",
           fontsize=8.5, va="bottom", color="0.3")
    b.annotate("stable triple approaches the\nescape saddles: T grows fast",
               xy=(0.1636, 10.08), xytext=(0.105, 9.6), fontsize=8.5, color="darkgreen",
               arrowprops=dict(arrowstyle="->", color="darkgreen"))
    b.set_ylabel("period T (time for one return to the section)")
    b.set_title("Period of each period-1 family")
    b.legend(loc="upper left", fontsize=8.5)
    for a_ in ax:
        a_.axvline(1 / 6, color="k", lw=0.9, ls=":")
        a_.set_xlabel("HH energy E")
        a_.set_xlim(0.015, 0.1715)
        a_.axvline(E0, color="0.6", lw=0.6)
    ax[0].text(1 / 6 + 0.0008, 0.3, "escape E = 1/6", rotation=90, ha="left", va="center",
               fontsize=8)
    ax[1].text(1 / 6 + 0.0008, 8.0, "escape E = 1/6", rotation=90, ha="left", va="center",
               fontsize=8)
    ax[1].text(E0 + 0.001, 10.9, "seeded at E = 1/12,\ncontinued both ways", fontsize=8,
               va="top", color="0.4")
    fig.suptitle("HH periodic orbits (numerical, continued in E): at what HH energies does each "
                 "period-1 family lose (or regain) stability?", fontsize=12)
    fig.tight_layout()
    fig.savefig(ps.figpath("periodic_families_hh.png"), dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    if "--compute" in sys.argv or not TABLE.exists():
        compute()
    plot()

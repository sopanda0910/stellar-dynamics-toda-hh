"""Item 1: follow every HH period-1 orbit found at E=1/12 up towards E=1/6 and
plot the Greene residue vs E (a bifurcation diagram).

Writes figures/periodic_families_hh.png and results/periodic_families_hh.txt
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh.periodic import scan_periodic, continue_family  # noqa: E402

E0 = 1 / 12
Es_up = np.linspace(E0, 1 / 6 - 1e-3, 41)[1:]
Es_down = np.linspace(E0, 0.02, 21)[1:]


def main():
    seeds = scan_periodic(E0, "hh", n=1, grid=15, threshold=0.03, max_seeds=25)
    # one representative per symmetry class: group by (rounded period, residue)
    reps = {}
    for po in seeds:
        reps.setdefault((round(po.T, 4), round(po.residue, 4)), po)
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    rows = []
    for k, po in enumerate(reps.values()):
        down = continue_family(po, Es_down)[::-1]
        up = continue_family(po, Es_up, verbose=True)
        fam = down[:-1] + up
        E = np.array([p.E for p in fam]); R = np.array([p.residue for p in fam])
        T = np.array([p.T for p in fam])
        label = f"family {k}: T(1/12)={po.T:.3f}"
        ax[0].plot(E, R, ".-", label=label)
        ax[1].plot(E, T, ".-", label=label)
        print(f"{label}: E from {E.min():.4f} to {E.max():.4f}, "
              f"R from {R[0]:.3f} to {R[-1]:.3f}")
        rows += [(k, p.E, p.z[0], p.z[1], p.T, p.residue) for p in fam]
    for a in ax:
        a.axvline(1 / 6, color="k", lw=0.8, ls="--"); a.set_xlabel("E")
    ax[0].axhspan(0, 1, color="g", alpha=0.08)
    ax[0].axhline(0, color="k", lw=0.5); ax[0].axhline(1, color="k", lw=0.5)
    ax[0].set_ylabel("Greene residue R  (stable for 0<R<1, shaded)")
    ax[1].set_ylabel("period T")
    ax[0].legend(fontsize=8)
    fig.suptitle("Hénon–Heiles period-1 families (continued from E = 1/12)")
    fig.tight_layout()
    fig.savefig(ROOT / "figures" / "periodic_families_hh.png", dpi=130)
    np.savetxt(ROOT / "results" / "periodic_families_hh.txt", np.array(rows),
               header="family E y py T residue", fmt="%d %.6f %.9f %.9f %.9f %.6f")


if __name__ == "__main__":
    main()

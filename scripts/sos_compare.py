"""Side-by-side x=0 surfaces of section (y, py) for Toda and HH.

Usage:  python scripts/sos_compare.py [E1 E2 ...]   (default 0.05 0.0833)
Writes figures/sos_compare.png
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from todahh import phi_toda, phi_hh, sos_points  # noqa: E402

PHI = {"toda": phi_toda, "hh": phi_hh}


def launch_grid(E, phi, n=14):
    """Launch points along py=0 on x=0, spanning the allowed y range."""
    ys = np.linspace(-0.6, 0.9, 4000)
    ok = ys[phi(0.0, ys) < E]
    return np.linspace(ok.min(), ok.max(), n + 2)[1:-1]


def main(energies):
    fig, axes = plt.subplots(len(energies), 2, figsize=(10, 4.6 * len(energies)),
                             squeeze=False)
    for row, E in enumerate(energies):
        for col, pot in enumerate(("toda", "hh")):
            ax = axes[row, col]
            for y0 in launch_grid(E, PHI[pot]):
                y, py = sos_points(E, y0, 0.0, t_end=1500.0, pot=pot)
                ax.plot(y, py, ",", ms=1)
            ax.set_title(f"{pot.upper()}  E = {E:g}")
            ax.set_xlabel("y")
            ax.set_ylabel("p_y")
    fig.tight_layout()
    out = Path(__file__).resolve().parents[1] / "figures" / "sos_compare.png"
    out.parent.mkdir(exist_ok=True)
    fig.savefig(out, dpi=130)
    print("wrote", out)


if __name__ == "__main__":
    main([float(a) for a in sys.argv[1:]] or [0.05, 1 / 12])

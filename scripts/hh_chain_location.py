"""Where HH itself puts the 1/5 and 1/8 chains at E = 0.105, in section area, with no theory.

HH's numerically integrated regular loop-side tori give rotation number rho against enclosed section area A
(results/hh_rho_area_E0.1050.npz; columns: side, rho, A). Orbits locked in island chains are dropped, rho(A) is fitted by a
quadratic to the tori on both sides of the chain, and A is read off where rho = 1/q. Tori very near the chain are excluded
because the island distorts rho there; the spread over several exclusion zones is the quoted uncertainty.
Writes results/hh_chain_location.txt.   Usage: .venv/Scripts/python scripts/hh_chain_location.py
"""
from fractions import Fraction
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
MAPPED = {"1/5": 0.0674, "1/8": 0.1675}            # area of the mapped resonant torus, results/torus_mapping_step1.txt
rows = np.load(ROOT / "results" / "hh_rho_area_E0.1050.npz")["rows"]
h = rows[rows[:, 0] == 0]                          # loop side
h = h[[abs(Fraction(x).limit_denominator(40) - x) > 1e-4 for x in h[:, 1]]]        # drop chain-locked orbits
lines = ["HH's own chain locations at E = 0.105 (section area, HH units): A where the fitted rho(A) of HH tori equals 1/q"]
for name, A0 in MAPPED.items():
    q, est = int(name[2:]), []
    for lo in (0.012, 0.015, 0.018, 0.021):
        d = np.abs(h[:, 2] - A0); s = (d > lo) & (d < 0.045)
        c = np.polyfit(h[s, 2] - A0, h[s, 1], 2); c[2] -= 1 / q
        r = np.roots(c); est.append(A0 + r[np.argmin(np.abs(r))].real)
    lines.append(f"  {name}: HH {np.mean(est):.4f} +- {np.ptp(est) / 2:.4f} (fits: {', '.join(f'{x:.4f}' for x in est)});  "
                 f"mapped resonant torus {A0:.4f}")
(ROOT / "results" / "hh_chain_location.txt").write_text("\n".join(lines) + "\n")
print("\n".join(lines))

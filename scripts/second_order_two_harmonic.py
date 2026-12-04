"""Two-harmonic ((0,3) + (0,6)) second-order pendulum about the triple orbit: stable and
unstable residues from the two fixed points (tests whether a (0,6) harmonic explains HH's
stable/unstable residue asymmetry; it does not). Writes results/second_order_two_harmonic.txt
"""
import sys, pickle
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "scripts")]
from resonances import load_rows_file, SUF7  # noqa: E402
import numpy as np
from second_order_resonant import correction, FIT, ENERGIES, rows_of

fam = np.loadtxt(ROOT / "results" / "periodic_families_hh.txt")
f = lambda k, c, E: float(np.interp(E, fam[fam[:, 0] == k][:, 1], fam[fam[:, 0] == k][:, c]))
refs = {"Toda": (load_rows_file("resonance_rows.pkl"), False),
        "structural": (load_rows_file("structural_rows.pkl"), True)}
phi = 0.1234 + np.linspace(0, 2 * np.pi, 20001)
out = []
for E in ENERGIES:
    line = [E, f(2, 5, E), f(1, 5, E)]
    msg = f"E={E:.4f} HH R_s={line[1]:.4f} R_u={line[2]:.4f} (ratio {line[1] / -line[2]:.2f})"
    for name, (rs_all, st) in refs.items():
        if st:
            rs = sorted([o for o in rs_all if abs(o["E"] - E) < 1e-9 and o["rows"] is not None], key=lambda r: r["E_T"])
            E2 = E / FIT[round(E, 5)][2]
        else:
            rs, E2 = rows_of(E, rs_all), E
        c3 = correction(rs, E2, K=(0, 3)); c6 = correction(rs, E2, K=(0, 6))
        G, Om1 = c3["G2"], c3["Om1"]
        for lab, H3, H6 in (("1st", c3["hK"], c6["hK"]), ("2nd", c3["hK"] + c3["C"], c6["hK"] + c6["C"])):
            V = 2 * np.real(H3 * np.exp(1j * phi)) + 2 * np.real(H6 * np.exp(2j * phi))
            d2 = -2 * np.real(H3 * np.exp(1j * phi)) - 8 * np.real(H6 * np.exp(2j * phi))
            dV = np.gradient(V, phi)
            crit = np.nonzero(np.sign(dV[:-1]) != np.sign(dV[1:]))[0]
            st_ = [d2[i] for i in crit if G * d2[i] > 0]; un = [d2[i] for i in crit if G * d2[i] < 0]
            rs_ = np.sin(np.pi * np.sqrt(G * st_[0]) / Om1) ** 2
            ru_ = -np.sinh(np.pi * np.sqrt(-G * un[0]) / Om1) ** 2
            if lab == "2nd":
                line += [abs(H6) / abs(H3), rs_, ru_]
            msg += f"\n   {name:10s} {lab}: |h06|/|h03|={abs(H6) / abs(H3):.4f}  R_s={rs_:.4f} R_u={ru_:.4f} (ratio {rs_ / -ru_:.2f})"
    print(msg, flush=True)
    out.append(line)
np.savetxt(ROOT / "results" / f"second_order_two_harmonic{SUF7}.txt", np.array(out), fmt="%.6g",
           header="E Rs_HH Ru_HH h6/h3_toda Rs2_toda Ru2_toda h6/h3_struct Rs2_struct Ru2_struct  (2nd-order resonant, (0,3)+(0,6) pendulum)")

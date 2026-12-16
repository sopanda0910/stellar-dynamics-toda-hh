"""Worked example for UPDATE.md / DERIVATIONS.md. Run from the repository root:
    .venv/Scripts/python r_updates/code/worked_example.py
Checks, with nothing taken from stored results except the two |h_K| and the twist of the mapped tori (part 4)."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from todahh.toda_aa import TodaAA, i_max
from todahh.potentials import phi_toda, henon_integral

print("1. Taylor terms P_n of Toda, against their polar forms (max difference over 1000 random points, r < 1)")
from math import factorial
rng = np.random.default_rng(0); x, y = rng.uniform(-0.7, 0.7, (2, 1000)); r2 = x*x + y*y
u = [2*np.sqrt(3)*x + 2*y, -2*np.sqrt(3)*x + 2*y, -4*y]
P = lambda n: sum(v**n for v in u) / (24*factorial(n))
for n, f, lab in ((2, r2/2, "r^2/2"), (3, x*x*y - y**3/3, "x^2 y - y^3/3"), (4, r2**2/2, "r^4/2"),
                  (5, r2*(x*x*y - y**3/3), "(r^5/3) sin 3 phi")):
    print(f"   P_{n} = {lab:18s}: {np.abs(P(n) - f).max():.1e}")

print("2. Toda toy potential: (theta, J) -> (x, p) -> (theta, J), and Omega = dH/dJ")
aa = TodaAA()
J = np.array([0.0805, 0.0600]); th = np.array([0.7, 2.0])
z = aa.xp(th, J); th2, J2 = aa.aa(z, guess=th)
h = 1e-6
g = [(aa.H(J + h*e) - aa.H(J - h*e)) / (2*h) for e in np.eye(2)]
E = aa.H(J)
print(f"   H(J) = {E:.10f};  energy of the image point - H(J) = {0.5*(z[2]**2+z[3]**2)+phi_toda(z[0], z[1])-E:+.1e}")
print(f"   round trip: |d theta| = {np.abs(th2-th).max():.1e}, |dJ| = {np.abs(J2-J).max():.1e}")
print(f"   Omega = {aa.Omega(J)};  dH/dJ (differences) = {np.array(g)}")

print("3. Symmetry: angle shift produced by a 120-degree rotation, in units of 2 pi / 3")
c, s = np.cos(2*np.pi/3), np.sin(2*np.pi/3)
R = np.array([[c, -s], [s, c]])
for JJ in (J, np.array([0.0805, 0.0250])):
    for th in ([0.7, 2.0], [3.1, 5.0]):
        z = aa.xp(np.array(th), JJ)
        zr = np.concatenate([R @ z[:2], R @ z[2:]])
        best = None
        for m1 in range(3):
            for m2 in range(3):
                try:
                    tr, _ = aa.aa(zr, guess=np.array(th) + 2*np.pi/3*np.array([m1, m2]))
                except Exception:
                    continue
                d = (tr - np.array(th)) % (2*np.pi) / (2*np.pi/3)
                if best is None:
                    best = d
        print(f"   J = {JJ}, theta = {th}: shift = {np.round(best, 6) % 3}")

print("4. Pendulum from the mapped tori at E = 0.105 (member units; sc converts areas to HH units)")
a, kap = 1.20658, 0.497396
sc = np.sqrt(kap) / a
for name, q, hK, w, rho in (("1/5", 5, 8.7144e-6, 1.17484, 0.7889), ("1/8", 8, 6.3738e-6, 1.13156, 0.7518)):
    r = rho * sc                                     # |d rho/dA| in member units
    G = 2*np.pi*q**2*w*r
    W = 8*np.sqrt(np.pi*hK/(w*r)) * sc
    nuT = np.sqrt(2*G*hK) * 2*np.pi*q/w
    print(f"   {name}: G = {G:.2f}, full width W = {W:.4f}, nu T_q = {nuT:.4f}, predicted traces "
          f"{2*np.cos(nuT):+.3f} (stable) {2*np.cosh(nuT):+.3f} (unstable)")
print(f"   s = (0.0332 + 0.0297)/2 / (0.1675 - 0.0674) = {(0.0332+0.0297)/2/(0.1675-0.0674):.3f}")

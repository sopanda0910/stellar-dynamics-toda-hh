"""Chain test independent of area gaps: HH libration around a chain's elliptic fixed point.

For a pendulum chain the rotation per q crossings at the island centre is rot_q = q^2 dA |drho/dA| / 2
(dA = half-width, areas in HH units), so measuring rot_q in HH checks |V| directly; comparing it with
the HH area gap tests the pendulum relation between libration and width.
Usage: python scripts/island_libration.py E p q side(0 loop, 1 island) second_order_pkl
"""
import sys, pickle, numpy as np
sys.path.insert(0, "."); sys.path.insert(0, "scripts")
from todahh import fastint
from todahh.potentials import phi_hh
from scipy.interpolate import CubicSpline
from resonant_reference import birkhoff_rho
E, p, q, side, pk = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
code = {0: "circ", 1: "lib"}[side]
H = np.load(f"results/hh_rho_area_E{E:.4f}.npz")["rows"]
h = H[(H[:, 0] == side) & (np.abs(H[:, 1] - p / q) < 2e-5)]
fastint.R_ESCAPE = 2.0
def launch(y, py, t=3000.0):
    w = np.array([[0.0, y, np.sqrt(2 * (E - phi_hh(0.0, y)) - py * py), py]])
    r = fastint.run(w, t, pot="hh", tangent=False, record_sos=True)
    k, tt, yy, pp = r["sos"]; o = np.argsort(tt)
    return yy[o], pp[o]
# start from the locked orbit with the smallest island
best = None
for y0, p0 in h[:, 3:5][:12]:
    y, pp = launch(y0, p0, 1500.0)
    ys, ps = y[::q], pp[::q]
    spread = np.ptp(ys) + np.ptp(ps)
    if best is None or spread < best[0]:
        best = (spread, ys.mean(), ps.mean())
c = np.array(best[1:])
for it in range(6):                     # centroid iteration towards the fixed point
    y, pp = launch(*c, 1500.0)
    c = np.array([y[::q].mean(), pp[::q].mean()])
y, pp = launch(*c, 1500.0); print(f"fixed point ({c[0]:.6f}, {c[1]:.6f}), residual spread {np.ptp(y[::q]):.1e}")
out = []
for d in (0.002, 0.004, 0.006, 0.008):
    y, pp = launch(c[0] + d, c[1])
    ys, ps = y[::q], pp[::q]
    ang = np.arctan2(ps - ps.mean(), ys - ys.mean())
    out.append((d, abs(birkhoff_rho(ang))))
    print(f"  offset {d}: rotation per {q} crossings {out[-1][1]:.5f}")
d, r = np.array(out).T
rot0 = np.polyval(np.polyfit(d ** 2, r, 1), 0.0)
print(f"HH rot_q (extrapolated to centre) {rot0:.5f}")
R = pickle.load(open(pk, "rb"))[code]
o = np.argsort(R["area"]); sp = CubicSpline(R["area"][o], R["rho"][o])
ch = [x for x in R["ch"] if (x["p"], x["q"]) == (p, q)][0]
rp = abs(sp.derivative()(ch["A"]))
for key, lab in (("dA1", "1st"), ("dA", "2nd")):
    pred = q * q * ch[key] * rp / 2
    print(f"  {lab} order: predicted rot_q {pred:.5f}   (width {2*ch[key]:.4f});  HH-equivalent full pendulum width {4*rot0/(q*q*rp):.4f}")

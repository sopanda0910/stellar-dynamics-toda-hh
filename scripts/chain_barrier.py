"""Barrier height of an HH resonance chain, from the stable and unstable periodic orbits.

For a chain (any 1-dof shape, not only a pendulum) the stable (elliptic) and unstable (hyperbolic) q-orbits
at the same energy differ in reduced action S = int p.dq by DeltaS = q * (barrier of the per-crossing
map Hamiltonian). For a pendulum of half-width dA (HH section area) and shear rho'_A:
    DeltaS = q dA^2 rho' / 2,         rot_q (libration per q crossings at the centre) = q^2 dA rho' / 2.
So DeltaS fixes the separatrix width whatever the shape, while rot_q measures only the curvature at the centre.
Usage: python scripts/chain_barrier.py E p q side(0 loop, 1 island) y_ell py_ell second_order_pkl
"""
import sys, pickle
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

sys.path.insert(0, "."); sys.path.insert(0, "scripts")
from todahh.potentials import phi_hh  # noqa: E402

E, p, q, side = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
y_e, py_e, pk = float(sys.argv[5]), float(sys.argv[6]), sys.argv[7]


def rhs(t, w):
    x, y, px, py, _ = w
    return [px, py, -x - 2 * x * y, -y - x * x + y * y, px * px + py * py]


def ev(t, w):
    return w[0]
ev.direction = 1


def qmap(z):
    """q-th return to x = 0, px > 0. Returns (y, py), period, reduced action."""
    y, py = z
    k2 = 2 * (E - phi_hh(0.0, y)) - py * py
    if k2 <= 0:
        raise ValueError("outside energy surface")
    w0 = [0.0, y, np.sqrt(k2), py, 0.0]
    s = solve_ivp(rhs, (0, 60.0 * q), w0, method="DOP853", rtol=1e-12, atol=1e-14, events=ev)
    te, we = s.t_events[0], s.y_events[0]
    keep = te > 1e-6
    te, we = te[keep], we[keep]
    if len(te) < q:
        raise ValueError("too few crossings")
    return we[q - 1][[1, 3]], te[q - 1], we[q - 1][4]


def newton(z, tol=1e-12):
    z = np.array(z, float)
    for _ in range(30):
        f = qmap(z)[0] - z
        if np.abs(f).max() < tol:
            break
        J, h = np.empty((2, 2)), 1e-7
        for j in range(2):
            dz = np.zeros(2); dz[j] = h
            J[:, j] = (qmap(z + dz)[0] - qmap(z - dz)[0]) / (2 * h)
        z = z - np.linalg.solve(J - np.eye(2), f)
    J = np.empty((2, 2)); h = 1e-7
    for j in range(2):
        dz = np.zeros(2); dz[j] = h
        J[:, j] = (qmap(z + dz)[0] - qmap(z - dz)[0]) / (2 * h)
    return z, np.trace(J), np.abs(qmap(z)[0] - z).max()


def images(z):
    """The q section points of the periodic orbit through z."""
    y, py = z
    w0 = [0.0, y, np.sqrt(2 * (E - phi_hh(0.0, y)) - py * py), py, 0.0]
    s = solve_ivp(rhs, (0, 60.0 * q), w0, method="DOP853", rtol=1e-12, atol=1e-14, events=ev)
    pts = s.y_events[0][s.t_events[0] > 1e-6][:q][:, [1, 3]]
    return pts


ze, tr_e, res_e = newton([y_e, py_e])
_, T_e, S_e = qmap(ze)
print(f"== E={E} chain {p}/{q} side {side}")
print(f"elliptic   ({ze[0]:.8f}, {ze[1]:.8f})  trace {tr_e:+.5f}  residual {res_e:.1e}  T {T_e:.6f}  S {S_e:.10f}")
pts = images(ze)                    # pts[k] = k-th crossing; each crossing advances the torus angle by p/q
j = pow(p, -1, q)                   # pts[j] is the torus neighbour of pts[0]
nb = pts[j % q]
gap = np.hypot(*(nb - pts[0]))
found = []
for fr in (0.5, 0.45, 0.55, 0.4, 0.6):
    g = pts[0] + fr * (nb - pts[0])
    for off in (0.0, 0.05, -0.05, 0.1, -0.1):   # step off the chord, normal to it
        n = np.array([-(nb - pts[0])[1], (nb - pts[0])[0]])
        try:
            zh, tr_h, res_h = newton(g + off * n)
            T_h = qmap(zh)[1]
        except (ValueError, np.linalg.LinAlgError):
            continue
        near = min(np.hypot(*(images(zh) - g).T)) < gap
        if abs(tr_h) > 2 and res_h < 1e-9 and abs(T_h / T_e - 1) < 0.01 and near:
            found.append((zh, tr_h, res_h)); break
    if found:
        break
if not found:
    sys.exit("no hyperbolic orbit found")
zh, tr_h, res_h = found[0]
_, T_h, S_h = qmap(zh)
dS = S_h - S_e
print(f"hyperbolic ({zh[0]:.8f}, {zh[1]:.8f})  trace {tr_h:+.5f}  residual {res_h:.1e}  T {T_h:.6f}  S {S_h:.10f}")
print(f"DeltaS (hyp - ell) = {dS:+.4e}")
code = {0: "circ", 1: "lib"}[side]
R = pickle.load(open(pk, "rb"))[code]
oo = np.argsort(R["area"]); sp = CubicSpline(R["area"][oo], R["rho"][oo])
ch = [x for x in R["ch"] if (x["p"], x["q"]) == (p, q)][0]
rp = abs(sp.derivative()(ch["A"]))
dA_hh = np.sqrt(2 * abs(dS) / (q * rp))
print(f"rho' {rp:.4f};  HH full width from barrier 2*sqrt(2|dS|/(q rho')) = {2 * dA_hh:.4f}")
for key, lab in (("dA1", "1st"), ("dA", "2nd")):
    print(f"  {lab} order: predicted DeltaS {q * ch[key] ** 2 * rp / 2:.4e}  (full width {2 * ch[key]:.4f});  "
          f"barrier ratio HH/pred {abs(dS) / (q * ch[key] ** 2 * rp / 2):.3f}")
# residue-based libration check: cos(2 pi rot_q) = tr/2 at the elliptic point
print(f"libration from elliptic trace: rot_q = {np.arccos(tr_e / 2) / (2 * np.pi):.5f}")

"""Option B: integrable 2D potentials from higher-dimensional lattices.

Restricting an integrable N-particle Toda lattice to a plane left invariant by
a symmetry of its Dynkin diagram ('folding') gives the rank-2 affine Toda
systems. Each is
    V(x) = sum_{i=0..2} n_i exp(alpha_i . x),   sum n_i alpha_i = 0,
with the alpha_i fixed (up to rotation and scale) by an affine Cartan matrix
A_ij = 2 alpha_i.alpha_j / alpha_j.alpha_j and n the null vector of A^T.
A_2^(1) is the Toda potential of this project; the others are not 3-fold
symmetric. Each is fitted to HH over the allowed region (uniform weight, the
microcanonical measure) with free scale a, strength kappa, rotation phi,
translation b and constant c:
    T(x) = kappa sum n_i exp(a alpha_i . R_phi (x - b)) + c.
Also reported: the small-oscillation frequency ratio of each system (HH: 1:1).

Writes results/affine_toda_fit.txt
"""
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import null_space
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh.potentials import phi_hh  # noqa: E402

CARTAN = {
    "A2(1)": [[2, -1, -1], [-1, 2, -1], [-1, -1, 2]],
    "D3(2)": [[2, -1, 0], [-2, 2, -2], [0, -1, 2]],     # weights (1,1,1), middle root long
    "C2(1)": [[2, -2, 0], [-1, 2, -1], [0, -2, 2]],     # weights (1,2,1), middle root short
    "A4(2)": [[2, -2, 0], [-1, 2, -2], [0, -1, 2]],
    "G2(1)": [[2, -1, 0], [-1, 2, -3], [0, -1, 2]],
    "D4(3)": [[2, -1, 0], [-1, 2, -1], [0, -3, 2]],
}
ENERGIES = [0.03, 1 / 12, 0.125, 0.15]


def roots(A):
    """Vectors alpha_i in R^2 with 2 a_i.a_j / a_j.a_j = A_ij (A symmetrisable)."""
    A = np.array(A, float)
    # symmetrise: A = D^-1 B with B symmetric, D = diag(2 / |a_j|^2)... solve |a_j|^2 = L_j
    L = np.ones(3)
    for _ in range(50):          # A_ij L_j = A_ji L_i
        for i in range(3):
            for j in range(3):
                if A[i, j] != 0 and A[j, i] != 0 and i < j:
                    L[j] = A[j, i] * L[i] / A[i, j]
    G = A * L[None, :] / 2.0
    if not np.allclose(G, G.T, atol=1e-9):
        raise ValueError("not symmetrisable as given")
    w, V = np.linalg.eigh(G)
    if w[0] < -1e-9 or abs(w[0]) > 1e-9:
        raise ValueError(f"Gram matrix not rank 2 PSD: {w}")
    X = V[:, 1:] * np.sqrt(w[1:])      # rows = alpha_i in R^2
    n = null_space(X.T)[:, 0]          # sum n_i alpha_i = 0
    if not (np.all(n > 1e-9) or np.all(n < -1e-9)):
        raise ValueError(f"no positive null combination: {n}")
    n = np.abs(n) / np.abs(n).min()
    return X, np.round(n, 6)


def region(E, m=300):
    x, y = np.meshgrid(np.linspace(-1, 1, m), np.linspace(-0.6, 1.0, m))
    s = (phi_hh(x, y) < E) & (x * x + y * y < 1.0)
    return x[s], y[s]


def fit(name, X, n, E):
    x, y = region(E)
    V = phi_hh(x, y)
    def T(p):
        a, k, phi, bx, by, c = p
        R = np.array([[np.cos(phi), -np.sin(phi)], [np.sin(phi), np.cos(phi)]])
        al = a * X @ R
        e = sum(n[i] * np.exp(al[i, 0] * (x - bx) + al[i, 1] * (y - by)) for i in range(3))
        return k * e + c
    best = None
    for phi0 in np.linspace(0, 2 * np.pi, 8, endpoint=False):
        for a0 in (1.5, 3.0):
            try:
                s = least_squares(lambda p: (V - T(p)) / E, [a0, 0.05, phi0, 0, 0, 0],
                                  bounds=([0.05, 1e-6, -10, -0.5, -0.5, -10], [20, 50, 10, 0.5, 0.5, 10]))
            except Exception:
                continue
            if best is None or s.cost < best.cost:
                best = s
    rms = np.sqrt(np.mean(best.fun ** 2))
    return rms, best.x


def main():
    rows = []
    for name, A in CARTAN.items():
        try:
            X, n = roots(A)
        except ValueError as e:
            print(f"{name}: {e}"); continue
        H = sum(n[i] * np.outer(X[i], X[i]) for i in range(3))
        ev = np.linalg.eigvalsh(H)
        ratio = np.sqrt(ev[1] / ev[0])
        ang = np.degrees(np.arccos(np.clip([X[i] @ X[j] / np.linalg.norm(X[i]) / np.linalg.norm(X[j])
                                            for i, j in ((0, 1), (1, 2), (0, 2))], -1, 1)))
        lens = np.linalg.norm(X, axis=1) / np.linalg.norm(X, axis=1).min()
        out = [f"{name}: n={n}, |alpha| ratios {np.round(lens, 3)}, angles {np.round(ang, 1)}, "
               f"small-oscillation frequency ratio {ratio:.3f}"]
        r_all = []
        for E in ENERGIES:
            rms, p = fit(name, X, n, E)
            r_all.append(rms)
            out.append(f"   E={E:.4f}: rms mismatch/E = {rms:.4f}  (a={p[0]:.3f}, phi={np.degrees(p[2]) % 360:.1f} deg, "
                       f"b=({p[3]:+.3f},{p[4]:+.3f}))")
        print("\n".join(out), flush=True)
        rows.append([ratio, *r_all])
    np.savetxt(ROOT / "results" / "affine_toda_fit.txt", np.array(rows), fmt="%.5f",
               header="freq_ratio " + " ".join(f"rms_E{E:.4f}" for E in ENERGIES) +
                      "   rows: " + " ".join(CARTAN))


if __name__ == "__main__":
    main()

"""Torus mapping with two toys: the Toda member (as in torus_mapping.py) against the isotropic harmonic oscillator.

Question: is Toda a better starting point than the harmonic oscillator for mapping HH's tori? Same target (HH at E = 0.105,
member units), same resonant tori (the 1/5 and 1/8 chains), same fitting code, same Fourier vectors and iteration budget;
only the toy changes.

Harmonic-oscillator toy (frequency w = HH's small-oscillation frequency in member units, 1/(a sqrt(kappa))), written in
circular modes:  x + iy = A+ e^{i th+} + A- e^{-i th-},  p_x + i p_y = i w (A+ e^{i th+} - A- e^{-i th-}),  A = sqrt(J/w).
The actions used are J1 = J+ + J-, J2 = J- with angles th1 = th+, th2 = th- - th+ (a unimodular change, so canonical).
This is the same basis as Toda's (J2 -> J1 at the clockwise loop orbit), and a 120-degree rotation shifts the angles by
(2 pi/3)(1, 1) mod 2 pi, as for Toda, so the same Fourier vectors are allowed (checked numerically). The map is analytic, so
there is no toy grid and no extrapolation. The oscillator is degenerate (both frequencies w), so there is no first-order
guess; its fits start from S = theta.J'.

Output (results/toy_comparison.txt):
  1. rms(H - <H>)/E on the resonant torus J'_res against the number of Fourier vectors, for both toys. The floor is the
     chain's own resonant term, sqrt(2)|h_K|/E, which a correct map must leave.
  2. For each toy at its largest mode set: steps 1-3 (15 tori, H'(J'), resonant torus, |h_K| in the new angles, island
     width), against HH's barrier. The actions and energy of a torus do not depend on the toy, so converged maps must agree.
Usage: .venv/Scripts/python scripts/toy_comparison.py [--plot]
"""
import pickle
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
import torus_mapping as tm  # noqa: E402

CACHE = ROOT / "results" / "toy_comparison.pkl"
N1S = (4, 8, 14, 20)                  # n1 <= N1: the mode sets compared
MAXFEV = 200
# configurations: (toy, |n2| max, point transformation?). The oscillator gets the wider n2 range and the canonical point
# transformation of point_transform.py, whose sin 3phi / cos 3phi terms can bend its circular loop orbit into HH's triangle.
CONFIGS = (("Toda", 24, False), ("HO", 24, False), ("HO", 40, False), ("HO", 40, True))


class HOToy:
    """Isotropic harmonic-oscillator toy in member units, same calling convention as torus_mapping.Toy."""

    def __init__(self, w):
        self.w = w

    def __call__(self, J1, J2):
        w = self.w
        Jp, Jm = J1 - J2, J2                                     # circular-mode actions
        bad = (Jp <= 0) | (Jm <= 0)                              # outside the oscillator's tori: flagged, clipped
        Jp, Jm = np.maximum(Jp, 1e-14), np.maximum(Jm, 1e-14)
        Ap, Am = np.sqrt(Jp / w), np.sqrt(Jm / w)
        ep, em = np.exp(1j * tm.T1), np.exp(-1j * (tm.T1 + tm.T2))   # e^{i th+}, e^{-i th-}
        q = Ap * ep + Am * em
        p = 1j * w * (Ap * ep - Am * em)
        # dA/dJ = A / (2J). J1 enters only through J+, J2 through J- and -J+.
        dqp, dpp = Ap / (2 * Jp) * ep, 1j * w * Ap / (2 * Jp) * ep   # d/dJ+
        dqm, dpm = Am / (2 * Jm) * em, -1j * w * Am / (2 * Jm) * em  # d/dJ-
        cplx = lambda a, b: np.array([a.real, a.imag, b.real, b.imag])
        Z = cplx(q, p)
        dZ1 = cplx(dqp, dpp)
        dZ2 = cplx(dqm - dqp, dpm - dpp)
        return Z, dZ1, dZ2, int(bad.sum())


def toda_toy(name):
    d = np.load(ROOT / "results" / f"torus_mapping_toy_{name.replace('/', '-')}.npz")
    return tm.Toy(d["A"], d["S"], d["Z"])


def p_start(toy_name, Jp, N):
    """Starting parameters: first-order guess for Toda; S = theta.J' (all s_n = c_n = 0) for the degenerate oscillator."""
    if toy_name == "Toda":
        s0, c0 = tm.first_order_guess(Jp, N)
    else:
        s0 = c0 = np.zeros(len(N))
    return np.concatenate([[tm.E2], s0, c0])


def make_toy(toy_name, chain):
    return toda_toy(chain) if toy_name == "Toda" else HOToy(1 / (tm.A_M * np.sqrt(tm.KAP)))


def fit_one(args):
    """Fit one torus J' with one toy and one mode set; with pt, the point transformation is fitted jointly
    (point_transform.fit_pt). Returns the fit without its large arrays."""
    toy_name, chain, Jp, n1, n2, pt = args[:6]
    c_fixed = args[6] if len(args) > 6 else None           # a fixed point transformation folded into H (steps 1-3)
    toy = make_toy(toy_name, chain)
    N = tm.mode_set(tm.CHAINS[chain]["K"], n1, n2)
    if pt:
        import point_transform as ptm
        if toy_name == "HO":                               # degenerate toy: start from S = theta.J'
            tm.first_order_guess = lambda Jp_, N_: (np.zeros(len(N_)), np.zeros(len(N_)))
        f = ptm.fit_pt(toy, np.asarray(Jp), N, use_pt=True, maxfev=MAXFEV)
        return dict(toy=toy_name, chain=chain, Jp=tuple(Jp), n1=n1, n2=n2, pt=True, M=len(N), rms=f["rms"], H=np.nan,
                    nfev=f["nfev"], nout=-1, c=f["pt"])
    if c_fixed is not None:
        import point_transform as ptm
        tm.H_t, tm.gradH_t = ptm.pt_hamiltonian(np.asarray(c_fixed))
    f = tm.fit_torus(toy, np.asarray(Jp), N, p0=p_start(toy_name, Jp, N), maxfev=MAXFEV)
    f.pop("Z"); f.pop("J")
    return dict(toy=toy_name, chain=chain, Jp=tuple(Jp), n1=n1, n2=n2, pt=False, M=len(N), **f)


def steps123(toy_name, chain, n1, n2, pool, c_pt=None):
    """Steps 1-3 of torus_mapping.py with the given toy (and optional fixed point transformation c_pt): resonant torus,
    |h_K| in the new angles, full island width. Returns None if the fitted tori give no resonance."""
    c = tm.CHAINS[chain]; K = np.array(c["K"])
    S1 = pickle.loads((ROOT / "results" / "torus_mapping_step1.pkl").read_bytes())[chain]
    J0 = S1["Jres"]; B0 = J0[0] - J0[1]
    As = J0[0] + np.array([-0.003, 0.0, 0.003]); Bs = B0 + np.linspace(-0.0045, 0.0045, 5)
    keys = [(A, B) for A in As for B in Bs]
    fl = pool.map(fit_one, [(toy_name, chain, (A, A - B), n1, n2, False, c_pt) for A, B in keys], chunksize=1)
    if c_pt is not None:                                   # the same transformation in this process too
        import point_transform as ptm
        H0, G0 = tm.H_t, tm.gradH_t
        tm.H_t, tm.gradH_t = ptm.pt_hamiltonian(np.asarray(c_pt))
    fits = dict(zip(keys, fl))
    Hf, gf, Hess = tm.Hq_model(fits)

    def J_on_shell(B):
        A = brentq(lambda A: Hf(np.array([A, A - B])) - tm.E2, As[0] - 0.03, As[-1] + 0.03)
        return np.array([A, A - B])

    def rho(B):
        Om = gf(J_on_shell(B))
        return Om[1] / Om.sum()
    try:
        Bres = brentq(lambda B: K @ gf(J_on_shell(B)), Bs[0], Bs[-1])
    except ValueError:
        return None
    Jres = J_on_shell(Bres)
    toy = make_toy(toy_name, chain)
    N = tm.mode_set(K, n1, n2)
    fr = tm.fit_torus(toy, Jres, N, p0=p_start(toy_name, Jres, N), maxfev=MAXFEV)
    d1, d2, _ = tm.param_derivs(fits, Jres)
    coeff, *_ = tm.new_angle_coeffs(toy, Jres, N, fr["p"], d1, d2)
    hK = abs(coeff(K))
    drho = (rho(Bres + 1e-5) - rho(Bres - 1e-5)) / 2e-5 / (2 * np.pi)
    W = 8 * np.sqrt(np.pi * hK / (gf(Jres).sum() * abs(drho))) * tm.SC
    worst = max(f["rms"] for f in fits.values()) / tm.E2
    if c_pt is not None:
        tm.H_t, tm.gradH_t = H0, G0
    return dict(Jres=Jres, A=2 * np.pi * Bres * tm.SC, hK=hK, W=W, drho=drho / tm.SC, rms=fr["rms"] / tm.E2,
                worst=worst, nfev=max(f["nfev"] for f in fits.values()))


def main():
    S1 = pickle.loads((ROOT / "results" / "torus_mapping_step1.pkl").read_bytes())
    S2 = pickle.loads((ROOT / "results" / "torus_mapping_step2.pkl").read_bytes())
    out = dict(conv={}, steps={})
    with Pool(12) as pool:
        tasks = [(t, ch, tuple(S1[ch]["Jres"]), n1, n2, pt) for t, n2, pt in CONFIGS for ch in ("1/5", "1/8") for n1 in N1S]
        for r in pool.map(fit_one, tasks, chunksize=1):
            out["conv"][(r["toy"], r["n2"], r["pt"], r["chain"], r["n1"])] = r
            print(f"{r['toy']:4s} |n2|<={r['n2']} pt={r['pt']!s:5s} {r['chain']} n1<={r['n1']:2d} ({r['M']:3d} modes): "
                  f"rms/E {r['rms'] / tm.E2:.2e}  nfev {r['nfev']}  outside toy {r['nout']}", flush=True)
        for ch in ("1/5", "1/8"):
            for t, n2, pt in CONFIGS:
                if t == "HO" and (n2, pt) != min(((c[1], c[2]) for c in CONFIGS if c[0] == "HO"),
                                                 key=lambda c: out["conv"][("HO", c[0], c[1], ch, N1S[-1])]["rms"]):
                    continue                                  # steps 1-3 only for the oscillator's best configuration
                c_pt = out["conv"][(t, n2, pt, ch, N1S[-1])].get("c") if pt else None
                s = steps123(t, ch, N1S[-1], n2, pool, c_pt)
                out["steps"][(t, n2, pt, ch)] = s
                print(f"{t} |n2|<={n2} pt={pt} {ch} steps 1-3: " + ("no resonance found on the fitted tori" if s is None else
                      f"A {s['A']:.4f}  |h_K| {s['hK']:.4e} (HH {S2[ch]['pt']['hh']:.4e})  W {s['W']:.4f}  rms/E {s['rms']:.1e}"),
                      flush=True)
    out["hh"] = {ch: S2[ch]["pt"]["hh"] for ch in ("1/5", "1/8")}
    CACHE.write_bytes(pickle.dumps(out))
    report(out)


def report(out):
    L = [f"Torus mapping at HH energy E = {tm.E_HH}: Toda toy vs harmonic-oscillator (HO) toy (member units, same target and code)",
         "1. rms(H - <H>)/E on the resonant torus J'_res against the Fourier vectors used ('outside': grid points where the map",
         "   leaves the toy's tori, i.e. needs J+ < 0 for the oscillator; '-' not recorded for joint fits with a point transformation)"]
    for ch in ("1/5", "1/8"):
        L.append(f"   {ch} chain; floor sqrt(2)|h_K|/E = {np.sqrt(2) * out['hh'][ch] / tm.E2:.2e}")
        for t, n2, pt in CONFIGS:
            row = [out["conv"][(t, n2, pt, ch, n1)] for n1 in N1S]
            lab = f"{t}{' + point transformation' if pt else ''}, |n2| <= {n2}"
            L.append(f"     {lab:40s} " + "  ".join(f"{r['M']:3d} modes {r['rms'] / tm.E2:.1e}"
                                                  + (f" (outside {r['nout']})" if r["nout"] > 0 else "") for r in row))
    L.append(f"2. Steps 1-3 with n1 <= {N1S[-1]} (HH units for areas and widths; |h_K| in member units)")
    for (t, n2, pt, ch), s in out["steps"].items():
        lab = f"{ch} {t}{' + PT' if pt else ''} |n2|<={n2}"
        L.append(f"   {lab:26s}: " + ("no resonance on the fitted tori (the maps did not converge)" if s is None else
                 f"resonant torus area {s['A']:.4f}  |h_K| {s['hK']:.4e} = {s['hK'] / out['hh'][ch]:.4f} x HH  "
                 f"d rho/dA {s['drho']:+.4f}  W {s['W']:.4f}  rms/E {s['rms']:.1e} (worst of 15 tori {s['worst']:.1e})"))
    (ROOT / "results" / "toy_comparison.txt").write_text("\n".join(L) + "\n")
    print("\n".join(L))


def plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from todahh import plotstyle as ps
    ps.use()
    out = pickle.loads(CACHE.read_bytes())
    fig, ax = plt.subplots(1, 2, figsize=(13, 5.0), layout="constrained", sharey=True)
    sty = {("Toda", 24, False): ("C2", "o-", "Toda toy"),
           ("HO", 24, False): ("C0", "s--", "oscillator toy, |n₂| ≤ 24"),
           ("HO", 40, False): ("C0", "s-", "oscillator toy, |n₂| ≤ 40"),
           ("HO", 40, True): ("C1", "D-", "oscillator toy + point transformation, |n₂| ≤ 40")}
    for a, ch in zip(ax, ("1/5", "1/8")):
        for cfg, (col, st, lab) in sty.items():
            rows = [out["conv"][(*cfg, ch, n)] for n in N1S]
            M = [r["M"] for r in rows]; R = [r["rms"] / tm.E2 for r in rows]
            a.plot(M, R, st, color=col, label=lab)
            for m, r_, row in zip(M, R, rows):
                if row["nout"] > 0:
                    a.plot(m, r_, "x", color="k", ms=9, mew=2)
        a.axhline(np.sqrt(2) * out["hh"][ch] / tm.E2, color="k", ls=":", lw=1.2,
                  label="floor: the chain's own term √2|h_K|/E")
        a.set(xscale="log", yscale="log", xlabel="number of Fourier vectors in the generating function",
              title=f"{ch} chain: its resonant torus, HH energy E = {tm.E_HH}")
    ax[0].plot([], [], "x", color="k", ms=9, mew=2, label="map leaves the toy's tori (invalid)")
    ax[0].set_ylabel("rms(H − ⟨H⟩) / E on the mapped torus  (lower is better)")
    h, l = ax[0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside lower center", ncol=3, fontsize=9)       # below the panels: no data covered
    fig.suptitle("Torus mapping onto HH: how close each toy's map gets to an invariant torus (numerical fits)", fontsize=11.5)
    fig.savefig(ps.figpath("torus_mapping__toys.png"))


if __name__ == "__main__":
    if "--plot" not in sys.argv:
        main()
    plot()

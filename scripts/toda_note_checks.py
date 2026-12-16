"""The plots and checks that toda.pdf asks for, drawn as figures.

1. figures/01_hh_phase_space/note_potential_contours.png  Toda contours (red) over HH contours (black), the note's figure 1.
2. figures/02_toda_tori/note_check1_spectrum.png     Check 1: the spectrum of x + i p_x along a Toda orbit; every
                                        line is an integer combination k1 Omega_1 + k2 Omega_2.
3. figures/02_toda_tori/note_check2_angles.png       Check 2: the angles theta(t) of points along an orbit are straight
                                        lines; slope Omega_2 / Omega_1 in theta space.
4. figures/02_toda_tori/note_actions_stepping.png    The note's own action recipe: walk round the torus along a cut
                                        (dy = 0 summing p_x dx; dx = 0 summing p_y dy; fixed R; fixed phi)
                                        and compare (1/2pi) oint p.dq with the period-lattice actions.

Cut tracing (item 4): on the torus, the vector field W = (g.X_I) X_H - (g.X_H) X_I, with g the
configuration-space gradient of the cut function c(q), is tangent to the torus and keeps c fixed.
This is the note's "solve for dp_x, dp_y at fixed dy = 0" written as an ODE, so turning points
(p_x = 0) need no special treatment. Along it we integrate p.dq and the angle change
dtheta = 2pi V^-1 (dt, ds). When the curve closes, Delta theta / 2pi is an integer vector n
(which cycle the cut is) and the stepping action must equal n.J.

Writes results/note_checks.txt.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh import plotstyle as ps  # noqa: E402
from todahh.potentials import phi_hh, phi_toda  # noqa: E402
from todahh.toda_torus import torus_on_section, flow_hi, x_h, x_i  # noqa: E402
from todahh.freq import naff, _window  # noqa: E402
from todahh.orbits import integrate  # noqa: E402

E = 1 / 12
FIG, RES = ROOT / "figures", ROOT / "results"
LOG = []


def log(s):
    print(s, flush=True)
    LOG.append(s)


# ------------------------------------------------------------------ 1. contours
def fig_contours():
    x = np.linspace(-0.98, 0.98, 500)
    y = np.linspace(-0.75, 1.05, 500)
    X, Y = np.meshgrid(x, y)
    levels = [1 / 96, 1 / 48, 1 / 24, 1 / 12, 1 / 8, 1 / 6, 0.25, 0.4]
    fig, ax = plt.subplots(figsize=(7.2, 6.6))
    ax.contour(X, Y, phi_hh(X, Y), levels=levels, colors="k", linewidths=1.0)
    ax.contour(X, Y, phi_toda(X, Y), levels=levels, colors="#c2352b", linewidths=1.0)
    ax.contour(X, Y, phi_hh(X, Y), levels=[1 / 6], colors="k", linewidths=2.2)
    ax.plot([0, np.sqrt(3) / 2, -np.sqrt(3) / 2], [1, -0.5, -0.5], "^", ms=10, mfc="gold", mec="k",
            mew=1.0, zorder=5)
    ax.plot([], [], "k-", label="Hénon–Heiles Φ_HH")
    ax.plot([], [], "-", color="#c2352b", label="Toda Φ_T")
    ax.plot([], [], "k-", lw=2.2, label="HH escape contour Φ = 1/6")
    ax.plot([], [], "^", ms=8, mfc="gold", mec="k", label="HH saddle points (Φ_HH = 1/6)")
    ax.set(xlabel="x", ylabel="y", aspect="equal", xlim=(x[0], x[-1]), ylim=(y[0], y[-1]),
           title="HH and Toda equipotentials Φ = 1/96, 1/48, 1/24, 1/12, 1/8, 1/6, 0.25, 0.4\n"
                 "identical near the origin (Δ = Φ_HH − Φ_T = O(r⁴)); Toda stays closed where HH opens")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.09), ncol=2, fontsize=8.5, framealpha=0.9)
    fig.savefig(ps.figpath("note_potential_contours.png"))
    plt.close(fig)


# ------------------------------------------------------------- 2. spectrum (check 1)
def best_k(w, Om, kmax=8):
    ks = [(a, b) for a in range(-kmax, kmax + 1) for b in range(-kmax, kmax + 1)]
    k = min(ks, key=lambda k: (abs(k[0] * Om[0] + k[1] * Om[1] - w), abs(k[0]) + abs(k[1])))
    return k, abs(k[0] * Om[0] + k[1] * Om[1] - w)


def fig_spectrum(tor):
    T, n = 2000.0, 40001
    sol = integrate(tor.z0, T, pot="toda", n_out=n, section=False)
    dt = sol.t[1] - sol.t[0]
    f = sol.y[0] + 1j * sol.y[2]
    fr, am = naff(f, dt, n_freq=10)
    spec = np.fft.fftshift(np.fft.fft(f * _window(n)))
    om = np.fft.fftshift(2 * np.pi * np.fft.fftfreq(n, dt))
    fig, ax = plt.subplots(1, 2, figsize=(14, 5.2), layout="constrained",
                           gridspec_kw=dict(width_ratios=[2.2, 1]))
    a = ax[0]
    a.semilogy(om, np.abs(spec), color="0.45", lw=0.8, label="windowed FFT of x + i p_x")
    rows = []
    lim = max(3.6, 1.08 * np.abs(fr).max())
    for w, A in zip(fr, am):
        k, err = best_k(w, tor.Omega)
        rows.append((w, abs(A), k, err))
        a.axvline(w, color="#c2352b", lw=0.7, alpha=0.6)
        a.text(w, min(abs(A) * 1.6, 2e-3), f"({k[0]},{k[1]})", rotation=90, ha="center", va="bottom",
               fontsize=7.5, color="#c2352b", bbox=dict(fc="white", ec="none", pad=0.5, alpha=0.8))
    a.plot([], [], color="#c2352b", label="NAFF lines, labelled by (k₁, k₂)")
    a.set(xlim=(-lim, lim), ylim=(1e-9, 1), xlabel="angular frequency ω",
          ylabel="|amplitude|", title=f"one Toda orbit (numerical), Toda energy E_T = 1/12, on the torus with "
                f"Ω = ({tor.Omega[0]:.4f}, {tor.Omega[1]:.4f})")
    a.legend(loc="upper left", fontsize=8.5)
    b = ax[1]
    for i, (w, A, k, err) in enumerate(rows):
        b.semilogy(i, max(err, 1e-16), "o", color="#c2352b")
    b.set(xticks=range(len(rows)), xticklabels=[f"({k[0]},{k[1]})" for *_, k, _ in rows],
          xlabel="NAFF line, labelled by its (k₁, k₂)", ylabel="|ω − (k₁Ω₁ + k₂Ω₂)|", ylim=(1e-14, 1e-2),
          title="every line is an integer combination\nof the torus frequencies")
    b.tick_params(axis="x", rotation=60, labelsize=8)
    fig.suptitle("Check of the Toda tori: every line in a Toda orbit's spectrum is k·Ω, an integer combination "
                 "of the torus frequencies from the period lattice", fontsize=12)
    fig.savefig(ps.figpath("note_check1_spectrum.png"))
    plt.close(fig)
    log("check 1 (NAFF lines of x + i p_x):")
    for w, A, k, err in rows:
        log(f"   omega={w:+.10f} |a|={A:.2e} k={k} |omega - k.Omega|={err:.1e}")


# ------------------------------------------------------------- 3. angles (check 2)
def fig_angles(tor):
    T2 = 2 * np.pi / abs(tor.Omega[1])
    ts = np.linspace(0, 1.6 * T2, 320)
    th, prev = [], np.zeros(2)
    for t in ts:
        z = flow_hi(tor.z0, t, 0.0)[0]
        g = np.mod(tor.Omega * t, 2 * np.pi)    # starting guess only; the angles come from Newton on z
        th.append(tor.angles_of(z, guess=g))
    th = np.array(th)
    un = np.unwrap(th, axis=0)
    slope = np.polyfit(ts, un, 1)[0]
    resid = un - np.outer(ts, tor.Omega)
    fig, ax = plt.subplots(1, 3, figsize=(16, 5), layout="constrained")
    a = ax[0]
    tl = np.linspace(0, ts[-1], 20000)                      # the predicted straight line theta = Omega t, wrapped
    L = np.mod(np.outer(tl, tor.Omega), 2 * np.pi)
    brk = np.nonzero(np.any(np.abs(np.diff(L, axis=0)) > np.pi, axis=1))[0] + 1
    for seg in np.split(L, brk):
        a.plot(seg[:, 0], seg[:, 1], color="#1d7a46", lw=0.6, alpha=0.35)
    a.plot(th[:, 0], th[:, 1], ".", ms=4, color="#1d7a46")
    a.plot([], [], color="#1d7a46", lw=0.8, alpha=0.5, label="predicted line θ = Ωt (wrapped)")
    a.plot([], [], ".", color="#1d7a46", label="angles recovered from the orbit")
    a.legend(fontsize=7.5, loc="upper right", framealpha=0.9)
    a.set(xlim=(0, 2 * np.pi), ylim=(0, 2 * np.pi), aspect="equal", xlabel="θ₁ (fast)", ylabel="θ₂ (slow)",
          title=f"points of one orbit in angle space\nstraight parallel lines, slope Ω₂/Ω₁ = {tor.Omega[1] / tor.Omega[0]:.4f}")
    a = ax[1]
    a.plot(ts, un[:, 0], color="#1f5f9e", label="θ₁(t)")
    a.plot(ts, un[:, 1], color="#1d7a46", label="θ₂(t)")
    a.plot(ts, tor.Omega[0] * ts, "k:", lw=1, label="Ω₁ t, Ω₂ t")
    a.plot(ts, tor.Omega[1] * ts, "k:", lw=1)
    a.set(xlabel="time t", ylabel="unwrapped angle", title="angles grow linearly in time")
    a.legend(fontsize=8.5)
    a = ax[2]
    a.semilogy(ts[1:], np.abs(resid[1:, 0]) + 1e-17, color="#1f5f9e", label="|θ₁ − Ω₁t|")
    a.semilogy(ts[1:], np.abs(resid[1:, 1]) + 1e-17, color="#1d7a46", label="|θ₂ − Ω₂t|")
    a.set(xlabel="time t", ylabel="deviation from a straight line (rad)", ylim=(1e-15, 1e-5),
          title=f"deviation from θ = Ωt;\nfitted slope / Ω − 1 = ({slope[0] / tor.Omega[0] - 1:+.1e}, "
                f"{slope[1] / tor.Omega[1] - 1:+.1e})")
    a.legend(fontsize=8.5)
    fig.suptitle("Check of the Toda angles: angles θ of points along one Toda orbit (Toda energy E_T = 1/12), "
                 "recovered from each phase-space point alone, advance as θ = Ωt", fontsize=12)
    fig.savefig(ps.figpath("note_check2_angles.png"))
    plt.close(fig)
    log(f"check 2: slope/Omega - 1 = {slope / tor.Omega - 1}, max |theta - Omega t| = {np.abs(resid).max():.1e}")


# ------------------------------------------------------- 4. stepping actions (note p.1)
CUTS = {
    "dy = 0  (Σ p_x dx)": lambda q: np.array([0.0, 1.0]),
    "dx = 0  (Σ p_y dy)": lambda q: np.array([1.0, 0.0]),
    "fixed R  (Σ p_φ dφ)": lambda q: q / np.hypot(*q),
    "fixed φ  (Σ p_R dR)": lambda q: np.array([-q[1], q[0]]) / (q @ q),
}
CUT_COL = dict(zip(CUTS, ["#c2352b", "#1f5f9e", "#1d7a46", "#b07d00"]))


def trace_cut(tor, z1, grad_c, tau_max=80.0):
    Vinv = np.linalg.inv(tor.V)

    def field(z):
        g = grad_c(z[:2])
        XH, XI = x_h(z), x_i(z)
        a, b = g @ XI[:2], -(g @ XH[:2])
        W = a * XH + b * XI
        nrm = np.linalg.norm(W)
        return W / nrm, np.array([a, b]) / nrm

    W1 = field(z1)[0]
    calls = [0]

    def rhs(_, w):
        calls[0] += 1
        if calls[0] > 200000:      # a cut level next to a saddle of c on the torus: the field
            raise RuntimeError("tracing stalled (cut near a critical level)")   # vanishes there
        z = w[:4]
        W, ab = field(z)
        return np.concatenate([W, 2 * np.pi * Vinv @ ab, [z[2] * W[0] + z[3] * W[1]]])

    def back(_, w):
        return (w[:4] - z1) @ W1
    back.direction = 1
    sol = solve_ivp(rhs, (0, tau_max), np.concatenate([z1, [0, 0, 0]]), method="DOP853",
                    rtol=1e-11, atol=1e-12, events=back, dense_output=True)
    for tau, w in zip(sol.t_events[0], sol.y_events[0]):
        if tau > 1e-3 and np.linalg.norm(w[:4] - z1) < 1e-6:
            curve = sol.sol(np.linspace(0, tau, 600))
            return w[6] / (2 * np.pi), w[4:6] / (2 * np.pi), curve
    raise RuntimeError("cut curve did not close")


STARTS = [(0.7, 1.9), (2.5, 0.4), (4.0, 3.3), (5.5, 5.0), (1.6, 4.4)]   # start angles on each torus


def fig_stepping(tors):
    """Each cut is started from several points on each torus. Depending on the level of the cut,
    the closed curve either wraps the torus (n != 0: the stepping sum is a real action, n.J) or is
    contractible (n = 0: oint p.dq = 0 on a Lagrangian torus, no action at all)."""
    rows = []
    for tor in tors:
        for th in STARTS:
            z1 = tor.point(th)
            for name, g in CUTS.items():
                try:
                    A, n, curve = trace_cut(tor, z1, g)
                except (RuntimeError, ValueError, FloatingPointError) as e:
                    log(f"   I={tor.I:+.4f} start {th} {name}: failed ({e})")
                    continue
                ni = np.rint(n)
                rows.append(dict(tor=tor, th=th, z1=z1, cut=name, A=A, n=n, ni=ni, pred=ni @ tor.J,
                                 curve=curve))
    log("stepping-method actions vs period-lattice actions (E = 1/12):")
    for r in rows:
        log(f"   I={r['tor'].I:+.4f} J=({r['tor'].J[0]:.6f},{r['tor'].J[1]:.6f}) start={r['th']} {r['cut']:22s} "
            f"(1/2pi) oint p.dq = {r['A']:+.9f}  cycle n = ({r['n'][0]:+.6f},{r['n'][1]:+.6f})  "
            f"n.J = {r['pred']:+.9f}  diff = {r['A'] - r['pred']:+.1e}")
    nz = [r for r in rows if np.any(r["ni"] != 0)]
    log(f"   {len(rows)} closed cuts: {len(nz)} wrap the torus (n != 0), {len(rows) - len(nz)} contractible (n = 0); "
        f"max |A - n.J|/J1 = {max(abs(r['A'] - r['pred']) / r['tor'].J[0] for r in rows):.1e}")

    fig, ax = plt.subplots(1, 2, figsize=(15, 6.6), layout="constrained")
    a = ax[0]
    show = tors[len(tors) // 2]
    Z = show.grid(48)
    a.plot(Z[0].ravel(), Z[1].ravel(), ".", ms=1.5, color="0.78", label="the torus (projected onto x, y)")
    shown = set()
    for r in rows:                                   # one wrapping and one contractible example per cut
        if r["tor"] is not show:
            continue
        kind = "wrap" if np.any(r["ni"] != 0) else "contr"
        if (r["cut"], kind) in shown:
            continue
        shown.add((r["cut"], kind))
        c, n = r["curve"], r["ni"].astype(int)
        a.plot(c[0], c[1], color=CUT_COL[r["cut"]], lw=1.8, ls="-" if kind == "wrap" else ":",
               label=f"{r['cut']}: n = ({n[0]}, {n[1]})" + ("" if kind == "wrap" else "  contractible"))
        a.plot(r["z1"][0], r["z1"][1], "*", color=CUT_COL[r["cut"]], ms=9, mec="k", mew=0.5)
    a.set(aspect="equal", xlabel="x", ylabel="y",
          title=f"the cuts on one Toda torus (Toda energy E_T = 1/12, I = {show.I:+.3f})\n"
                "solid: the cut wraps the torus; dotted: a contractible loop (∮p·dq = 0); ★ = start")
    a.legend(fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=2)      # below the axes: off the data
    b = ax[1]
    for name in CUTS:
        for kind, mk in (("wrap", "o"), ("contr", "x")):
            rr = [r for r in rows if r["cut"] == name and (np.any(r["ni"] != 0) == (kind == "wrap"))]
            if rr:
                b.semilogy([r["tor"].I for r in rr], [abs(r["A"] - r["pred"]) / r["tor"].J[0] + 1e-16 for r in rr],
                           mk, color=CUT_COL[name], ms=6, ls="none",
                           label=f"{name}, " + ("wraps (n ≠ 0)" if kind == "wrap" else "contractible (n = 0)"))
    labelled = set()
    for r in nz:                                     # one label per (torus, cut, n): starts repeat them
        n = r["ni"].astype(int)
        if (r["tor"].I, r["cut"], tuple(n)) in labelled:
            continue
        labelled.add((r["tor"].I, r["cut"], tuple(n)))
        b.annotate(f"({n[0]},{n[1]})", (r["tor"].I, abs(r["A"] - r["pred"]) / r["tor"].J[0] + 1e-16),
                   fontsize=6.5, color=CUT_COL[r["cut"]], xytext=(3, 3), textcoords="offset points")
    b.set(xlabel="Hénon's integral I of the torus (position across the torus family; Toda energy E_T = 1/12)",
          ylabel="|(1/2π)∮p·dq − n·J| / J₁", ylim=(1e-16, 1e-3),
          title="the stepping sum equals n·J, an integer combination of the\nperiod-lattice actions "
                "(labels: n); contractible cuts give 0")
    b.legend(fontsize=7.5, ncol=2, loc="upper left")
    fig.suptitle("Check of the Toda actions: (1/2π)∮p·dq summed along a cut round the torus, against the "
                 "period-lattice actions J", fontsize=12)
    fig.savefig(ps.figpath("note_actions_stepping.png"))
    plt.close(fig)


def main():
    """Default: everything. '--only contours,spectrum,angles,stepping' redraws a subset."""
    ps.use()
    only = (sys.argv[sys.argv.index("--only") + 1].split(",") if "--only" in sys.argv
            else ["contours", "spectrum", "angles", "stepping"])
    if "contours" in only:
        fig_contours()
    tor = torus_on_section(E, 0.25, 0.05)
    log(f"reference torus: E=1/12 through (y, p_y) = (0.25, 0.05): I={tor.I:+.5f} "
        f"J=({tor.J[0]:.6f},{tor.J[1]:.6f}) Omega=({tor.Omega[0]:.6f},{tor.Omega[1]:.6f})")
    if "spectrum" in only:
        fig_spectrum(tor)
    if "angles" in only:
        fig_angles(tor)
    if "stepping" not in only:
        return
    tors = []
    for y in np.linspace(-0.22, 0.30, 7):
        try:
            tors.append(torus_on_section(E, float(y), 0.0, ref=tors[-1] if tors else None))
        except (RuntimeError, ValueError, np.linalg.LinAlgError) as e:
            log(f"   torus at y={y:.3f}: skipped ({e})")
    tors.sort(key=lambda t: t.I)
    fig_stepping(tors)
    (RES / "note_checks.txt").write_text("\n".join(LOG) + "\n", encoding="utf8")


if __name__ == "__main__":
    main()

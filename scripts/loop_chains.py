"""Head-to-head, part 3: the weak loop resonances (island chains around the
loop orbit).

Toda first order (results/resonances_E*.npz): K = (1, k2) resonances near the
loop (I > 0 side) with pendulum half-width dp in the action conjugate to K.theta.
In the (fast, slow) basis the rotation number about the loop orbit is
rho = Omega_2 / (Omega_1 + Omega_2), so K = (1, k2) <-> rho = 1/(1 - k2):
(1,-4) -> 1/5, (1,-7) -> 1/8.

HH (measured): orbits launched along p_y = 0 between the X point and the loop
centre; rho = mean angle advance per section crossing about the loop fixed
point / 2 pi. Island chains = plateaus where rho is exactly rational.  If the
line p_y = 0 passes through a chain's X points instead of its islands, the
chain shows up as a jump of rho across the rational value ('rho gap').

Predicted along the same line: each HH point z -> I(z) -> torus on the
Phase 3 energy curve -> rho from Toda frequencies, and from Toda + dh0/dJ.
Chain edges: J1 = J1_r +- dp (K1 = 1) -> I -> y on the line.

The oscillator (Gustavson) normal form is integrable with only the 1:1
resonance kept, so it has no secondary chains at all (prediction: width 0).

Usage
  python scripts/loop_chains.py          # integrate (900 orbits x T=15000 per E; slow) + analyse + plot
  python scripts/loop_chains.py --plot   # analyse + plot from results/loop_chains_E*.npz (seconds)

Writes results/loop_chains_E*.npz (ys, rho, rho_T, rho_B), results/loop_chains.txt,
figures/loop_chains.png
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh import fastint  # noqa: E402
from todahh import plotstyle as ps  # noqa: E402
from todahh.potentials import phi_hh, henon_integral  # noqa: E402

ENERGIES = [0.105, 0.125, 0.145]
N_LINE, T_RUN = 900, 15000.0
TOL = 2.5e-4
HH_RATIONALS = (3, 4, 5, 6, 7, 8)    # HH plateaus searched at rho = 1/q


def hh_w(E, y, py=0.0):
    return np.array([0.0, y, np.sqrt(max(2 * (E - phi_hh(0.0, y)) - py * py, 0.0)), py])


def rotation_numbers(E, ys, yc):
    w0 = np.array([hh_w(E, y) for y in ys])
    fastint.R_ESCAPE = 2.0
    r = fastint.run(w0, T_RUN, pot="hh", tangent=False, record_sos=True)
    k, t, y, py = r["sos"]
    o = np.lexsort((t, k))
    k, y, py = k[o], y[o], py[o]
    ang = np.arctan2(py, y - yc)
    rho = np.full(len(ys), np.nan)
    for i in range(len(ys)):
        a = np.unwrap(ang[k == i])
        if len(a) > 50 and not r["escaped"][i]:
            rho[i] = abs(a[-1] - a[0]) / (2 * np.pi * (len(a) - 1))
    return rho


def plateaus(ys, rho, val):
    m = np.abs(rho - val) < TOL
    if not m.any():
        return []
    out, i = [], 0
    idx = np.nonzero(m)[0]
    start = prev = idx[0]
    for j in idx[1:]:
        if j != prev + 1:
            out.append((ys[start], ys[prev], prev - start + 1)); start = j
        prev = j
    out.append((ys[start], ys[prev], prev - start + 1))
    return [p for p in out if p[2] >= 2]


def line_geometry(E, fam):
    loop, tri = fam[fam[:, 0] == 0], fam[fam[:, 0] == 1]
    yc = np.interp(E, loop[:, 1], loop[:, 2])
    yX = np.interp(E, tri[:, 1], tri[:, 2])
    return yc, yX, np.linspace(yX + 0.002, yc - 0.002, N_LINE)


def toda_on_line(E, ys):
    I_line = np.array([henon_integral(hh_w(E, y)) for y in ys])
    d = np.load(ROOT / "results" / f"resonances_E{E:.5f}.npz")
    us, Iu, Om, Ob, J = d["us"], d["I"], d["Om"], d["Ob"], d["J"]
    pos = us > 0
    srt = np.argsort(Iu[pos])
    Ip, Omp, Obp, Jp = Iu[pos][srt], Om[pos][srt], Ob[pos][srt], J[pos][srt]
    rho_T = np.interp(I_line, Ip, Omp[:, 1] / Omp.sum(1), left=np.nan, right=np.nan)
    rho_B = np.interp(I_line, Ip, Obp[:, 1] / Obp.sum(1), left=np.nan, right=np.nan)
    return d, I_line, Ip, Jp, rho_T, rho_B


def compute(fam):
    for E in ENERGIES:
        yc, yX, ys = line_geometry(E, fam)
        rho = rotation_numbers(E, ys, yc)
        _, _, _, _, rho_T, rho_B = toda_on_line(E, ys)
        np.savez(ROOT / "results" / f"loop_chains_E{E:.5f}.npz", ys=ys, rho=rho, rho_T=rho_T, rho_B=rho_B)


def analyse(E, fam):
    """From the saved rotation-number line: Toda chains (centre, edges in y),
    HH plateaus/jumps.  Returns (rows for loop_chains.txt, things to plot)."""
    z = np.load(ROOT / "results" / f"loop_chains_E{E:.5f}.npz")
    ys, rho, rho_T, rho_B = z["ys"], z["rho"], z["rho_T"], z["rho_B"]
    d, I_line, Ip, Jp, _, _ = toda_on_line(E, ys)
    rows, chains = [], []
    for i, K in enumerate(d["res_k"]):
        if K[0] != 1 or d["res_u"][i] <= 0:
            continue
        val = 1 / (1 - K[1])
        J1r, dp = float(d["res_J"][i][0]), float(d["res_dp"][i])
        # J1 is monotonic in I on this side near the loop: edges in I
        Ied = []
        for J1e in (J1r - dp, J1r + dp):
            f = np.interp(J1e, Jp[::-1, 0] if Jp[0, 0] > Jp[-1, 0] else Jp[:, 0],
                          Ip[::-1] if Jp[0, 0] > Jp[-1, 0] else Ip)
            Ied.append(f)
        Ir = float(d["res_I"][i])
        ok = np.isfinite(I_line)
        y_of = lambda I0: np.interp(I0, I_line[ok], ys[ok])   # I increases toward the loop centre
        y_r, y_e = y_of(Ir), sorted(y_of(I) for I in Ied)
        pl = plateaus(ys, rho, val)
        # the line p_y = 0 can pass between a chain's islands (through its X
        # points): then the chain shows as a jump of rho across val. Width
        # in rotation-number units: HH jump vs Toda pendulum width x d rho/dy
        reg = np.isfinite(rho)
        yy, rr = ys[reg], rho[reg]
        jumps = [(abs(rr[j + 1] - rr[j]), j) for j in range(len(rr) - 1)
                 if min(rr[j], rr[j + 1]) <= val <= max(rr[j], rr[j + 1])]
        # keep the crossing closest to the centre (the regular side)
        jumps = sorted(jumps, key=lambda q: -yy[q[1]])[:1]
        gap_hh = jumps[0][0] if jumps else np.nan
        y_hh = 0.5 * (yy[jumps[0][1]] + yy[jumps[0][1] + 1]) if jumps else np.nan
        slope = np.interp(y_r, ys[1:], np.diff(rho_B) / np.diff(ys))
        gap_toda = abs(slope) * (y_e[1] - y_e[0])
        print(f"   rho-gap across 1/{1 - K[1]}: HH {gap_hh:.2e} at y={y_hh:.4f}; Toda pendulum {gap_toda:.2e}"
              f" at y={y_r:.4f}", flush=True)
        hh_w_ = sum(p[1] - p[0] for p in pl)
        hh_loc = np.mean([0.5 * (p[0] + p[1]) for p in pl]) if pl else np.nan
        rows.append((E, K[0], K[1], val, y_r, y_e[1] - y_e[0], hh_loc, hh_w_, len(pl), y_hh, gap_hh, gap_toda))
        chains.append(dict(q=1 - K[1], val=val, y_r=y_r, y_e=y_e, y_hh=y_hh, gap_hh=gap_hh))
        print(f"E={E:.4f} K=({K[0]},{K[1]}) rho=1/{1 - K[1]}: Toda predicts y={y_r:.4f}, width {y_e[1] - y_e[0]:.2e}"
              f" | HH plateau(s) {[(round(p[0], 4), round(p[1], 4)) for p in pl]}, width {hh_w_:.2e}", flush=True)
    hh_pl = []
    for q in HH_RATIONALS:
        for p in plateaus(ys, rho, 1 / q):
            hh_pl.append((q, p))
            print(f"E={E:.4f}: HH chain rho=1/{q} at y in [{p[0]:.4f}, {p[1]:.4f}] ({p[2]} orbits)", flush=True)
    return rows, dict(ys=ys, rho=rho, rho_T=rho_T, rho_B=rho_B, chains=chains, hh_pl=hh_pl)


TODA_BARE, TODA_H0, TODA_BAND = "#4393c3", "#b2182b", "#f4a582"


def plot(P):
    ps.use()
    fig, ax = plt.subplots(1, len(ENERGIES), figsize=(6 * len(ENERGIES), 5.9), sharey=True)
    for c, E in enumerate(ENERGIES):
        p, a = P[E], ax[c]
        ys = p["ys"]
        a.plot(ys, p["rho"], "k.", ms=2.2, zorder=3)
        a.plot(ys, p["rho_T"], "-", color=TODA_BARE, lw=1.8)
        a.plot(ys, p["rho_B"], "-", color=TODA_H0, lw=2)
        for ch in p["chains"]:
            a.axhline(ch["val"], color="0.55", lw=0.8, ls=":")
            a.text(ys[-1], ch["val"], f"ρ = 1/{ch['q']} ", fontsize=8, va="bottom", ha="right", color="0.35")
            a.axvspan(*ch["y_e"], color=TODA_BAND, alpha=0.6, lw=0)
            a.plot(ch["y_r"], ch["val"], "v", color=TODA_H0, ms=8, mec="k", mew=0.6, zorder=4)
            if np.isfinite(ch["y_hh"]) and ch["gap_hh"] < 0.05:
                # at E = 0.145 the crossing of 1/8 is at the edge of the chaotic sea
                txt = (f"HH: ρ crosses 1/{ch['q']} at the\nedge of the chaotic sea\n(no clean chain)"
                       if E > 0.14 else f"HH 1/{ch['q']} chain: jump in ρ\n(the line passes through\nits X points)")
                a.annotate(txt, (ch["y_hh"], ch["val"]),
                           (ch["y_hh"] + 0.02, ch["val"] + 0.12), fontsize=8, ha="left",
                           arrowprops=dict(arrowstyle="->", color="k", lw=0.8))
        for q, pl in p["hh_pl"]:
            a.axvspan(pl[0], pl[1], color="0.6", alpha=0.35, lw=0)
            a.text(0.5 * (pl[0] + pl[1]), 0.485, f"1/{q}", fontsize=7.5, ha="center", va="top", color="0.25")
        a.set(xlabel="y on the line p_y = 0   (left end: X point,  right end: loop orbit)",
              title=f"E = {E}", ylim=(0, 0.5), xlim=(ys[0] - 0.005, ys[-1] + 0.005))
        if c == 0:
            a.set_ylabel("rotation number ρ about the loop orbit\n(turns per section crossing)")
    ax[0].text(0.02, 0.6, "scatter on the left:\nchaotic orbits (ρ undefined)", transform=ax[0].transAxes,
               fontsize=8, color="0.3")
    hand = [Line2D([], [], color="k", marker=".", ls="", ms=6, label="HH, measured ρ (one orbit per point, T = 15000)"),
            Line2D([], [], color=TODA_BARE, lw=1.8, label="Toda frequencies only (zeroth order)"),
            Line2D([], [], color=TODA_H0, lw=2, label="Toda + ∂h₀/∂J (first order)"),
            Patch(color="0.6", alpha=0.35, label="HH island chain: ρ locked at 1/q (label at top)"),
            Patch(color=TODA_BAND, alpha=0.6, label="Toda first-order chain: pendulum separatrix width"),
            Line2D([], [], color=TODA_H0, marker="v", mec="k", mew=0.6, ls="", ms=8,
                   label="Toda first-order chain centre (bands may be too thin to see)"),
            Line2D([], [], color="0.55", ls=":", label="resonant value ρ = 1/q of a Toda (1, k₂) resonance")]
    fig.legend(handles=hand, loc="lower center", ncol=4, frameon=False, fontsize=9)
    fig.suptitle("Island chains around the loop orbit: where HH has them vs where Toda first order predicts them\n"
                 "ρ = mean angle turned about the loop fixed point per section crossing ÷ 2π; a chain = an interval "
                 "where ρ sits at a rational 1/q.  The oscillator normal form predicts no chains at all.",
                 fontsize=11)
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    fig.savefig(ROOT / "figures" / "loop_chains.png", dpi=110)
    plt.close(fig)


def main():
    fam = np.loadtxt(ROOT / "results" / "periodic_families_hh.txt")
    if "--plot" not in sys.argv:
        compute(fam)
    rows, P = [], {}
    for E in ENERGIES:
        r, P[E] = analyse(E, fam)
        rows += r
    plot(P)
    np.savetxt(ROOT / "results" / "loop_chains.txt", np.array(rows), fmt="%.6g",
               header="E K1 K2 rho Toda_y_centre Toda_width_in_y HH_plateau_y HH_plateau_width HH_n_plateaus "
                      "HH_jump_y HH_rho_gap Toda_rho_gap")


if __name__ == "__main__":
    main()

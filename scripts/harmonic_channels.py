"""Which angular harmonic of Delta = Phi_HH - Phi_Toda makes HH chaotic?

Phi = Phi_Toda + l0 D0 + l3 D3 + l6 Drest   (todahh/harmonics.py)
  D0    central part        (-r^4/2 - 2r^6/9 - ...)
  D3    sin 3theta part     (-r^5/3 - ...) sin 3theta
  Drest m >= 6 harmonics    (+r^6 cos6theta/45 + ...)
(0,0,0) = Toda, (1,1,1) = HH.

Path A, "switch on from Toda": one channel l = 0.25 ... 1, others 0.
Path B, "switch off from HH": one channel l = 0 ... 0.75, others 1.
SALI chaos maps (100^2, T = 3000, as scripts/toda_to_hh.py). Maps at energies
above a potential's escape saddle are skipped.

Also: size of each channel, max |D_m| / E over HH's bounded region at E.

Writes results/harmonic_channels.txt, figures/harmonic_channels.png,
figures/harmonic_channels_maps.png
"""
import sys
from multiprocessing import Pool
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh.family import register, escape_energy  # noqa: E402
from todahh.grid import chaos_map_cached  # noqa: E402
from todahh.harmonics import name_harm, channels  # noqa: E402
from todahh.potentials import phi_hh  # noqa: E402
from todahh import plotstyle as ps  # noqa: E402

ENERGIES = [1 / 12, 0.125, 0.15]
LAM_ON = [0.25, 0.5, 0.75, 1.0]
LAM_OFF = [0.0, 0.25, 0.5, 0.75]
CH = ["central D0", "m=3 D3", "m≥6 rest"]
N_MAP, T_MAP = 100, 3000.0


def vec(path, c, l):
    v = [0.0] * 3 if path == "on" else [1.0] * 3
    v[c] = l
    return tuple(v)


def pot(v):
    if v == (0.0, 0.0, 0.0):
        return "toda"
    if v == (1.0, 1.0, 1.0):
        return "hh"
    return register(name_harm(*v))


def points():
    out = []
    for c in range(3):
        out += [("on", c, l) for l in LAM_ON] + [("off", c, l) for l in LAM_OFF]
    return out


def work(task):
    E, v = task
    name = pot(v)
    esc = escape_energy(name) if name not in ("toda", "hh") else (np.inf if name == "toda" else 1 / 6)
    if E >= 0.98 * esc:
        print(f"E={E:.4f} {v}: above escape {esc:.4f}, skipped", flush=True)
        return dict(E=E, v=v, chaotic=np.nan, esc=esc)
    cm = chaos_map_cached(E, pot=name, n=N_MAP, t_end=T_MAP)
    frac = cm["chaotic"][cm["mask"]].mean()
    print(f"E={E:.4f} {v}: chaotic {frac:.4f}", flush=True)
    return dict(E=E, v=v, chaotic=frac, esc=esc)


def sizes(E):
    x, y = np.meshgrid(np.linspace(-1, 1, 801), np.linspace(-0.6, 1.0, 641))
    m = (phi_hh(x, y) < E) & (x * x + y * y < 1.0)
    d0, d3, dr, _ = channels(x[m], y[m])
    return [np.abs(d[0]).max() / E for d in (d0, d3, dr)]


def main():
    tasks = sorted({(E, vec(p, c, l)) for E in ENERGIES for p, c, l in points()}
                   | {(E, (0.0, 0.0, 0.0)) for E in ENERGIES} | {(E, (1.0, 1.0, 1.0)) for E in ENERGIES})
    with Pool(14) as pool:
        res = pool.map(work, tasks, chunksize=1)
    get = {(r["E"], r["v"]): r for r in res}
    with open(ROOT / "results" / "harmonic_channels.txt", "w") as f:
        f.write("# E l0 l3 l6 chaotic_fraction escape_energy\n")
        for r in res:
            f.write(f"{r['E']:.5f} {r['v'][0]:.3f} {r['v'][1]:.3f} {r['v'][2]:.3f} {r['chaotic']:.5f} {r['esc']:.5f}\n")
        f.write("# channel size max|D_m|/E over HH's bounded region: E D0 D3 Drest\n")
        for E in ENERGIES:
            f.write("# " + " ".join(f"{q:.4g}" for q in [E] + sizes(E)) + "\n")

    plot()


FORMULA = ["D₀ = r²/2 − (I₀(4r) − 1)/8\n   = −r⁴/2 − 2r⁶/9 − …",
           "D₃ = [r³/3 − I₃(4r)/4] sin 3θ\n   = −(r⁵/3) sin 3θ − …",
           "D₆₊ = −(m ≥ 6 harmonics of Toda)\n   = +(r⁶/45) cos 6θ + …"]
CH_LONG = ["central part D₀", "sin 3θ part D₃", "cos 6θ-and-higher part D₆₊"]


def load():
    res = []
    for line in open(ROOT / "results" / "harmonic_channels.txt", encoding="utf8"):
        if line.startswith("#"):
            continue
        E, l0, l3, l6, f, esc = map(float, line.split())
        res.append(dict(E=round(E, 5), v=(l0, l3, l6), chaotic=f, esc=esc))
    return res


def plot():
    ps.use()
    get = {(r["E"], r["v"]): r for r in load()}

    def g(E, v):
        return get[(round(E, 5), tuple(float(q) for q in v))]

    fig, ax = plt.subplots(2, 3, figsize=(15, 8.6), sharey=True)
    elab = {1 / 12: "E = 1/12", 0.125: "E = 0.125", 0.15: "E = 0.15"}
    mk = dict(zip(ENERGIES, ["o", "s", "^"]))
    for c in range(3):
        for k, E in enumerate(ENERGIES):
            col = ps.energy_color(E)
            la = [0.0] + LAM_ON
            ra = [g(E, (0, 0, 0))] + [g(E, vec("on", c, l)) for l in LAM_ON]
            lb = LAM_OFF + [1.0]
            rb = [g(E, vec("off", c, l)) for l in LAM_OFF] + [g(E, (1, 1, 1))]
            for row, (ls_, rs) in enumerate([(la, ra), (lb, rb)]):
                ax[row, c].plot(ls_, [r["chaotic"] for r in rs], "-", marker=mk[E], color=col, label=elab[E])
                bad = [l for l, r in zip(ls_, rs) if not np.isfinite(r["chaotic"])]
                if bad:   # unbound: stagger the x marks so the energies stay distinguishable
                    ax[row, c].plot(bad, [-0.03 * (k + 1)] * len(bad), "x", color=col, ms=8, mew=2)
        ax[0, c].set(title=f"Toda + λ × ({CH_LONG[c]}) only",
                     xlabel="strength λ of this part  (0 = pure Toda)")
        ax[1, c].set(title=f"HH with its {CH_LONG[c]} scaled by λ",
                     xlabel="strength λ of this part  (1 = HH;  0 = replaced by Toda's)")
        ax[0, c].text(0.03, 0.97, FORMULA[c], transform=ax[0, c].transAxes, va="top", fontsize=8.5,
                      bbox=dict(fc="w", ec="0.7", alpha=0.9))
    for a in ax[:, 0]:
        a.set_ylabel("chaotic fraction of the section\n(SALI < 10⁻⁸ by t = 3000)")
    for a in (ax[0, 0], ax[1, 1]):
        a.text(0.5, 0.45, "×: potential unbound at this E\n(escape saddle below E), not computed",
               transform=a.transAxes, ha="center", fontsize=8.5, color="0.3")
    for a in ax.ravel():
        a.legend(loc="center left", fontsize=8)
        a.set_xlim(-0.04, 1.04)
        a.set_ylim(-0.12, 0.9)
    ax[1, 2].legend(loc="center right", bbox_to_anchor=(1.0, 0.3), fontsize=8)
    fig.suptitle("Which angular part of Δ = Φ_HH − Φ_Toda makes HH chaotic?   "
                 "Φ = Φ_Toda + λ₀D₀ + λ₃D₃ + λ₆D₆₊\n"
                 "top: switch one part on in Toda;   bottom: switch one part off in HH")
    fig.tight_layout()
    fig.savefig(ROOT / "figures" / "harmonic_channels.png")

    # columns (HH with Toda's sin3θ part, and Toda + the full central part, are unbound at
    # every E shown, so the bounded half-way potential Toda + D0/2 is shown instead)
    show = [("Toda", (0, 0, 0)),
            ("Toda + ½ central part\n(Toda's anisotropy,\nweakened confinement)", (0.5, 0, 0)),
            ("Toda + sin 3θ part", (0, 1, 0)),
            ("Toda + cos 6θ+ part", (0, 0, 1)),
            ("HH − central part\n(Toda's confinement,\nHH's anisotropy)", (0, 1, 1)),
            ("HH − cos 6θ+ part", (1, 1, 0)),
            ("HH", (1, 1, 1))]
    fig, ax = plt.subplots(len(ENERGIES), len(show), figsize=(2.15 * len(show) + 1.6, 2.35 * len(ENERGIES) + 1.4),
                           squeeze=False, layout="constrained")
    im = None
    for i, E in enumerate(ENERGIES):
        for j, (lab, v) in enumerate(show):
            a = ax[i, j]
            a.grid(False)
            r = g(E, v)
            if not np.isfinite(r["chaotic"]):
                a.text(0.5, 0.5, f"unbound at this E\n(escape saddle\nat E = {r['esc']:.3f})", ha="center",
                       va="center", transform=a.transAxes, fontsize=8)
                a.set_xticks([]); a.set_yticks([])
                txt = "—"
            else:
                v = tuple(float(q) for q in v)
                im = ps.sali_image(a, chaos_map_cached(E, pot=pot(v), n=N_MAP, t_end=T_MAP))
                txt = f"{r['chaotic']:.1%} chaotic"
                a.text(0.03, 0.97, txt, transform=a.transAxes, va="top", fontsize=7.5,
                       bbox=dict(fc="w", ec="none", alpha=0.8, pad=1.5))
                if j:
                    a.set_yticklabels([])
            if i == 0:
                a.set_title(lab, fontsize=8.5)
            if i == len(ENERGIES) - 1:
                a.set_xlabel("y", fontsize=9)
            if j == 0:
                a.set_ylabel(f"E = {elab[E][4:]}\n{ps.SECTION_PY}")
    ps.sali_colorbar(fig, im, ax, shrink=0.7)
    fig.suptitle("Poincaré sections x = 0, p_x > 0 (horizontal y, vertical p_y), coloured by log₁₀ SALI: "
                 "black/purple = chaotic, cream = regular.\n"
                 "HH's chaos disappears when its central part is replaced by Toda's (5th column), "
                 "and appears in Toda when Toda's confinement is weakened (2nd column).")
    fig.savefig(ROOT / "figures" / "harmonic_channels_maps.png")


if __name__ == "__main__":
    if "--plot" in sys.argv:
        plot()
    else:
        main()


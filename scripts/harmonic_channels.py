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
    for c in range(3):
        for E in ENERGIES:
            col = ps.energy_color(E)
            la = [0.0] + LAM_ON
            fa = [g(E, (0, 0, 0))["chaotic"]] + [g(E, vec("on", c, l))["chaotic"] for l in LAM_ON]
            ax[0, c].plot(la, fa, "o-", color=col, label=f"E = {E:.4g}")
            lb = LAM_OFF + [1.0]
            rb = [g(E, vec("off", c, l)) for l in LAM_OFF] + [g(E, (1, 1, 1))]
            ax[1, c].plot(lb, [r["chaotic"] for r in rb], "o-", color=col, label=f"E = {E:.4g}")
            bad = [l for l, r in zip(lb, rb) if not np.isfinite(r["chaotic"])]
            if bad:
                ax[1, c].plot(bad, [0.0] * len(bad), "x", color=col, ms=9, mew=2)
        ax[0, c].set(title=f"Toda + λ × ({CH_LONG[c]}) only",
                     xlabel="strength λ of this part  (0 = pure Toda)")
        ax[1, c].set(title=f"HH with its {CH_LONG[c]} scaled by λ",
                     xlabel="strength λ of this part  (1 = HH;  0 = replaced by Toda's)")
        ax[0, c].text(0.03, 0.97, FORMULA[c], transform=ax[0, c].transAxes, va="top", fontsize=8.5,
                      bbox=dict(fc="w", ec="0.7", alpha=0.9))
    for a in ax[:, 0]:
        a.set_ylabel("chaotic fraction of the section\n(SALI < 10⁻⁸ by t = 3000)")
    ax[1, 1].text(0.5, 0.6, "×: potential unbound at this E\n(escape saddle below E), not computed",
                  transform=ax[1, 1].transAxes, ha="center", fontsize=8.5, color="0.3")
    for a in ax.ravel():
        a.legend(loc="center left", fontsize=8)
        a.set_xlim(-0.04, 1.04)
    fig.suptitle("Which angular part of Δ = Φ_HH − Φ_Toda makes HH chaotic?   "
                 "Φ = Φ_Toda + λ₀D₀ + λ₃D₃ + λ₆D₆₊\n"
                 "top: switch one part on in Toda;   bottom: switch one part off in HH")
    fig.tight_layout()
    fig.savefig(ROOT / "figures" / "harmonic_channels.png")

    show = [("Toda", (0, 0, 0))] + [(f"Toda + {CH_LONG[c]}", vec("on", c, 1.0)) for c in range(3)] + \
           [(f"HH − {CH_LONG[c]}", vec("off", c, 0.0)) for c in range(3)] + [("HH", (1, 1, 1))]
    fig, ax = plt.subplots(len(ENERGIES), len(show), figsize=(2.3 * len(show) + 1.5, 2.6 * len(ENERGIES)),
                           squeeze=False)
    im = None
    for i, E in enumerate(ENERGIES):
        for j, (lab, v) in enumerate(show):
            a = ax[i, j]
            a.grid(False)
            r = g(E, v)
            if not np.isfinite(r["chaotic"]):
                a.text(0.5, 0.5, f"unbound\n(escape at E = {r['esc']:.3f})", ha="center", va="center",
                       transform=a.transAxes, fontsize=8)
                a.set_xticks([]); a.set_yticks([])
                ttl = lab
            else:
                v = tuple(float(q) for q in v)
                im = ps.sali_image(a, chaos_map_cached(E, pot=pot(v), n=N_MAP, t_end=T_MAP))
                ttl = f"{lab}\nchaotic {r['chaotic']:.1%}"
            a.set_title(ttl, fontsize=8)
            if i == len(ENERGIES) - 1:
                a.set_xlabel("y", fontsize=9)
            if j == 0:
                a.set_ylabel(f"E = {E:.4g}\n{ps.SECTION_PY}")
    ps.sali_colorbar(fig, im, ax, shrink=0.8, pad=0.01)
    fig.suptitle("Poincaré sections x = 0 (axes y, p_y) coloured by log₁₀ SALI: dark = chaotic, light = regular.\n"
                 "Columns: Toda | Toda plus one part of Δ | HH minus one part of Δ | HH")
    fig.savefig(ROOT / "figures" / "harmonic_channels_maps.png")


if __name__ == "__main__":
    if "--plot" in sys.argv:
        plot()
    else:
        main()


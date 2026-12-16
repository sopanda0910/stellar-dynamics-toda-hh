"""Test: what property of a potential decides how chaotic it is?

Three candidate explanations for why Toda's central part suppresses HH's chaos
(docs/sections/harmonics.md):

 H0 'twist detunes': Toda's stiff central part adds twist (amplitude-dependent
    frequencies), detuning resonances.  Predicts: regular potentials have the
    LARGER spread of rotation numbers.
 H1 'frequency range': the 1:1 oscillator's tori differ only in a slow
    precession frequency; their section rotation numbers span [0, rho_loop]
    (rho_loop = rotation number about the loop orbit).  Only resonances 1/q
    with 1/q < rho_loop exist, with strength falling steeply with q.  A small
    rho_loop admits only weak high-order resonances.  Predicts: chaos grows
    with rho_loop.
 H2 'amplitude': extra confinement just shrinks orbits at fixed E, so the
    angle-dependent part of the potential is smaller.  Predicts: chaos is a
    function of eps = max |Phi - <Phi>_theta| / E over the allowed region.

Measured for every potential with a cached chaos map: HH + beta r^4/2
(beta = 0 ... 1, 'ord<3+beta>' / 'toda4'), the angular-channel family
'harm<l0>_<l3>_<l6>', Toda, HH; E = 1/12, 0.125, 0.15, 0.163.
rho_loop from the loop orbit's residue, R = sin^2(pi rho) (R > 1: the loop
orbit has period-doubled, rho passed 1/2).

Writes results/twist_test.txt, figures/05_origin_of_chaos/twist_test.png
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
from todahh.family import register  # noqa: E402
from todahh.potentials import POTENTIALS  # noqa: E402
from todahh.periodic import find_periodic, return_map  # noqa: E402
from todahh import plotstyle as ps  # noqa: E402

ENERGIES = [1 / 12, 0.125, 0.15, 0.163]


def cached_maps():
    out = []
    for f in sorted((ROOT / "results").glob("chaosmap_*_n100_T3000.npz")):
        name, Es = f.stem[len("chaosmap_"):].rsplit("_E", 1)
        E = float(Es.split("_")[0])
        if not any(abs(E - e) < 1e-4 for e in ENERGIES):
            continue
        if name in ("hh", "toda") or name.startswith(("ord", "harm")) or name == "toda4":
            out.append((name, E, f))
    return out


def label(name):
    if name.startswith("ord"):
        return "HH + βr⁴/2", float(name[3:]) - 3
    if name == "toda4":
        return "HH + βr⁴/2", 1.0
    if name == "hh":
        return "HH + βr⁴/2", 0.0
    if name == "toda":
        return "Toda", np.nan
    return "angular channels", np.nan


def loop_orbit(name, E):
    """Loop orbit = symmetric fixed point of the section map on p_y = 0, y > 0."""
    phi = POTENTIALS[name][0]
    ys = np.linspace(0.02, 0.9, 120)
    best = []
    for y in ys:
        if phi(0.0, y) >= E:
            break
        try:
            z1, _ = return_map(np.array([y, 0.0]), E, name)
        except (ValueError, RuntimeError):
            continue
        best.append((np.hypot(z1[0] - y, z1[1]), y))
    for _, y in sorted(best)[:6]:
        po = find_periodic(np.array([y, 0.0]), E, name)
        if po is not None and abs(po.z[1]) < 1e-6 and po.z[0] > 0 and 4.5 < po.T < 9:
            return po
    return None


def anisotropy(name, E, n_r=300, n_t=180):
    """eps = max over the allowed region of |Phi - angular mean| / E."""
    phi = POTENTIALS[name][0]
    r = np.linspace(1e-3, 1.5, n_r)[:, None]
    t = np.linspace(0, 2 * np.pi, n_t, endpoint=False)[None, :]
    V = phi(r * np.cos(t), r * np.sin(t))
    A = V - V.mean(1, keepdims=True)
    # allowed region connected to the origin: radii below the first r where
    # V >= E along every direction is crossed (star-shaped region)
    ok = np.cumprod(V < E, axis=0).astype(bool)
    return np.abs(A[ok]).max() / E


def work(task):
    name, E, f = task
    if name not in ("hh", "toda"):
        register(name)
    cm = np.load(f)
    frac = float(cm["chaotic"][cm["mask"]].mean())
    po = loop_orbit(name, E)
    if po is None:
        R = np.nan
    else:
        R = po.residue
    rho = np.arcsin(np.sqrt(np.clip(R, 0, 1))) / np.pi if np.isfinite(R) else np.nan
    if np.isfinite(R) and R > 1:
        rho = 0.5
    eps = anisotropy(name, E)
    fam, beta = label(name)
    print(f"{name:22s} E={E:.4f} chaotic={frac:.4f} R_loop={R:.4f} rho_loop={rho:.4f} eps={eps:.4f}", flush=True)
    return dict(name=name, E=E, chaotic=frac, R=R, rho=rho, eps=eps, fam=fam, beta=beta,
                y_loop=po.z[0] if po is not None else np.nan)


def main():
    tasks = cached_maps()
    with Pool(14) as pool:
        res = pool.map(work, tasks, chunksize=1)
    with open(ROOT / "results" / "twist_test.txt", "w", encoding="utf8") as fh:
        fh.write("# potential E chaotic_fraction R_loop rho_loop eps_anisotropy y_loop\n")
        for r in res:
            fh.write(f"{r['name']} {r['E']:.5f} {r['chaotic']:.5f} {r['R']:.6f} {r['rho']:.5f} {r['eps']:.5f} {r['y_loop']:.5f}\n")
    plot(res)


def load():
    res = []
    for line in open(ROOT / "results" / "twist_test.txt", encoding="utf8"):
        if line.startswith("#"):
            continue
        n, E, f, R, rho, eps, yl = line.split()
        fam, beta = label(n)
        res.append(dict(name=n, E=float(E), chaotic=float(f), R=float(R), rho=float(rho), eps=float(eps),
                        fam=fam, beta=beta))
    return res


def plot(res):
    ps.use()
    fig, ax = plt.subplots(1, 2, figsize=(14, 5.8), sharey=True)
    mk = {"HH + βr⁴/2": "o", "angular channels": "s", "Toda": "*"}
    FAM_LABEL = {"HH + βr⁴/2": "HH + βr⁴/2, β = 0 … 1  (β = 0: HH)",
                 "angular channels": "Φ_Toda + λ₀D₀ + λ₃D₃ + λ₆D₆₊",
                 "Toda": "Toda"}
    for a, key, xl in [(ax[0], "rho", "rotation number ρ_loop about the loop orbit, from its residue\n"
                                       "(= span of section rotation numbers across the torus family)"),
                       (ax[1], "eps", "anisotropy ε = max |Φ − ⟨Φ⟩_θ| / E over the allowed region\n"
                                      "(size of the angle-dependent part of the potential)")]:
        for fam in mk:
            sel = [r for r in res if r["fam"] == fam and np.isfinite(r[key])]
            a.scatter([r[key] for r in sel], [max(r["chaotic"], 3e-5) for r in sel],
                      c=[ps.energy_color(r["E"]) for r in sel], marker=mk[fam], s=55 if fam != "Toda" else 140,
                      edgecolor="k", lw=0.5, label=FAM_LABEL[fam])
        a.set_yscale("log")
        a.set_ylim(2e-5, 1.5)
        a.set_xlabel(xl)
        a.axhspan(2e-5, 6e-5, color="0.9", zorder=0)
    for q in (3, 4, 5):
        ax[0].axvline(1 / q, color="0.5", ls=":", lw=0.8)
        ax[0].text(1 / q, 1.2, f"1/{q}", ha="center", fontsize=8, color="0.4")
    ax[0].set_ylabel("chaotic fraction of the section\n(log scale; grey band = exactly 0)")
    ax[0].set_title("(a) Chaos vs ρ_loop  (1/5, 1/4, 1/3 marked)")
    ax[1].set_title("(b) Chaos vs anisotropy ε")
    ax[1].legend(loc="lower right", bbox_to_anchor=(1, 0.12), fontsize=9)      # empty corner: no data underneath
    ps.energy_colorbar(fig, ax, lo=0.02, label="energy E of the potential (marker colour)")
    fig.suptitle("What decides how chaotic a potential is: the span of rotation numbers, or the size of the "
                 "anisotropy?\nEach point: one potential at one energy; all numerical (SALI chaos maps of the "
                 "section x = 0, p_x > 0, t = 3000; loop-orbit residue)", fontsize=11.5)
    fig.savefig(ps.figpath("twist_test.png"))


if __name__ == "__main__":
    if "--plot" in sys.argv:
        plot(load())
    else:
        main()

"""Head-to-head of every integrable starting point tried for HH perturbation theory.

Methods (all compared with HH itself):
  oscillator  Birkhoff-Gustavson normal form, orders N = 8, 10 (results/stability_compare.txt)
  toda1       Toda + first-order perturbation theory (Phase 3)
  toda2       Toda + first- and second-order averages of Delta (scripts/second_order.py)
  fitH0       integrable H(J) with HH's measured frequencies (scripts/fitted_reference.py)
  struct      structurally fitted integrable Toda member kappa Phi_T(a x), first order
              (scripts/toda_family_fit.py, scripts/structural_toda.py)
Quantities: rotation number about the loop orbit, stable / unstable triple-orbit
residues, period of the stable triple orbit, width of the 1/5 loop chain
(rotation-number units).

Writes results/reference_comparison.txt, figures/reference_comparison.png
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh import plotstyle as ps  # noqa: E402

R = lambda f: np.loadtxt(ROOT / "results" / f)
EN = np.array([0.03, 0.05, 1 / 12, 0.105, 0.125, 0.145])


def rho_of(Rv):
    return np.arcsin(np.sqrt(np.clip(Rv, 0, 1))) / np.pi


def collect():
    fam = R("periodic_families_hh.txt")
    f = lambda k, c: np.interp(EN, fam[fam[:, 0] == k][:, 1], fam[fam[:, 0] == k][:, c])
    lr = R("loop_rotation.txt")
    # HH 1/5 chain width measured through the island centres (scripts/chain_width_hh.py; the
    # earlier p_y = 0 measure of scripts/loop_chains.py crosses the X points and underestimates it ~6x)
    cw = R("chain_width_hh.txt")
    gap_hh = np.interp(EN, cw[:, 0], cw[:, 4], left=np.nan, right=np.nan)
    D = {"HH": dict(loop=lr[:, 1], Rs=f(2, 5), Ru=f(1, 5), T=f(2, 4), gap=gap_hh)}
    S = R("stability_compare.txt")
    for N in (8, 10):
        s = S[S[:, 0] == N]
        g = lambda c: np.interp(EN, s[:, 1], s[:, c])
        D[f"oscillator N={N}"] = dict(loop=rho_of(g(2)), Rs=g(6), Ru=g(4), T=g(7), gap=np.zeros(len(EN)))
    tp = R("stability_toda_pendulum.txt")
    fr = R("fitted_reference.txt")
    fE = lambda c: np.interp(EN, fr[:, 0], fr[:, c], left=np.nan, right=np.nan)
    D["Toda, 1st order"] = dict(loop=lr[:, 3], Rs=tp[:, 1], Ru=tp[:, 2], T=tp[:, 3],
                                gap=np.where(EN > 0.1, fE(18), np.nan))
    so = R("second_order.txt")
    D["Toda + 2nd-order average"] = dict(loop=so[:, 4], Rs=fE(10), Ru=fE(11), T=fE(12), gap=np.full(len(EN), np.nan))
    D["Toda, HH's frequencies (fitted H₀)"] = dict(loop=np.full(len(EN), np.nan), Rs=fE(15), Ru=fE(16), T=fE(17),
                                                  gap=np.where(EN > 0.1, fE(19), np.nan))
    st = R("structural_toda.txt")
    sE = lambda c: np.interp(EN, st[:, 0], st[:, c])
    D["structural Toda member, 1st order"] = dict(loop=sE(4), Rs=sE(7), Ru=sE(8), T=sE(11),
                                                  gap=np.where(EN > 0.1, sE(12), np.nan))
    sd = R("structural_toda_deformation_fit.txt")
    dE = lambda c: np.interp(EN, sd[:, 0], sd[:, c])
    D["deformation-optimal Toda member, 1st order"] = dict(loop=dE(4), Rs=dE(7), Ru=dE(8), T=dE(11),
                                                           gap=np.where(EN > 0.1, dE(12), np.nan))
    ar = R("asymmetric_resonance.txt")          # cols 17-20: structural, 2nd order, full one-resonance model
    aE = lambda c: np.interp(EN, ar[:, 0], ar[:, c])
    sf = R("second_order_full.txt")              # col 12: second-order full width of the 1/5 chain
    D["structural member, 2nd order + full resonance"] = dict(
        loop=sE(5), Rs=aE(17), Ru=aE(18), T=aE(19),
        gap=np.where(EN > 0.1, np.interp(EN, sf[:, 0], sf[:, 12], left=np.nan, right=np.nan), np.nan))
    return D


STYLE = {"HH": dict(color="k", marker="o", lw=2.4),
         "oscillator N=8": dict(color="#6baed6", marker="v", ls="-."),
         "oscillator N=10": dict(color="#08519c", marker="^", ls="--"),
         "Toda, 1st order": dict(color="C3", marker="s", ls="-"),
         "Toda + 2nd-order average": dict(color="C1", marker="D", ls=":"),
         "Toda, HH's frequencies (fitted H₀)": dict(color="C4", marker="P", ls=":"),
         "structural Toda member, 1st order": dict(color="C2", marker="*", ms=11, lw=2.2),
         "deformation-optimal Toda member, 1st order": dict(color="C8", marker="X", ls="--"),
         "structural member, 2nd order + full resonance": dict(color="#00441b", marker="h", lw=2.2, ls="-")}


def main():
    ps.use()
    D = collect()
    keys = [("loop", "rotation number about the loop orbit"),
            ("Rs", "stable triple orbit: residue R"),
            ("Ru", "unstable triple orbit: residue R"),
            ("T", "period of the stable triple orbit"),
            ("gap", "width of the 1/5 loop chain (Δρ)")]
    with open(ROOT / "results" / "reference_comparison.txt", "w", encoding="utf8") as fh:
        fh.write("# relative error vs HH (prediction/HH - 1); chain: ratio prediction/HH\n")
        for q, lab in keys:
            fh.write(f"# {lab}\n# {'E':>8s} " + " ".join(f"{m[:28]:>30s}" for m in D) + "\n")
            for i, E in enumerate(EN):
                fh.write(f"  {E:8.4f} " + " ".join(f"{D[m][q][i]:30.5g}" for m in D) + "\n")
    fig, ax = plt.subplots(2, 3, figsize=(17, 9.5), layout="constrained")
    ax = ax.ravel()
    for a, (q, lab) in zip(ax, keys):
        for m, d in D.items():
            y = d[q]
            if q == "gap" and m.startswith("oscillator"):
                continue
            if np.all(~np.isfinite(y)):
                continue
            a.plot(EN, y, label=m, **{"ms": 6, **STYLE[m]})
        a.set(xlabel="energy E", title=lab)
    ax[0].set_ylabel("ρ_loop  (fitted H₀ matches HH by construction: not shown)")
    ax[1].set_ylabel("R = (2 − Tr M)/4  (> 1: unstable)")
    ax[2].set_ylabel("R  (< 0: unstable)")
    ax[3].set_ylabel("period T")
    ax[4].set_yscale("log")
    ax[4].set_ylabel("Δρ across the chain (log)")
    ax[4].text(0.03, 0.96, "oscillator normal form: no loop chains at all (width 0)\n"
               "HH at E = 0.145: chain dissolved in the chaotic sea", transform=ax[4].transAxes, fontsize=8, color="0.3", va="top")
    hl = {}
    for a in ax[:5]:
        for h_, l_ in zip(*a.get_legend_handles_labels()):
            hl.setdefault(l_, h_)
    order = [m for m in STYLE if m in hl]
    h, l = [hl[m] for m in order], order
    ax[5].axis("off")
    ax[5].legend(h, l, loc="center", fontsize=10, title="integrable starting point", frameon=False)
    fig.suptitle("Which integrable starting point predicts Hénon–Heiles best?  "
                 "Black = HH (measured); each curve = one perturbation theory", fontsize=12.5)
    fig.savefig(ROOT / "figures" / "reference_comparison.png")
    for q, lab in keys:
        print(lab)
        for m, d in D.items():
            if m == "HH":
                continue
            rel = d[q] / D["HH"][q] - 1
            print(f"   {m:38s} " + " ".join(f"{v:+7.1%}" if np.isfinite(v) else "    —  " for v in rel))


if __name__ == "__main__":
    main()

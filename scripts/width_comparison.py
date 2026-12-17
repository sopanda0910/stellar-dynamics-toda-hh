"""How wide does each method make HH's 1/5 and 1/8 island chains? HH energy E = 0.105, all widths in section area (HH units).

Top row: HH's own regular tori near each chain (rho against enclosed area; numerical, results/hh_rho_area_E0.1050.npz),
showing the gap the chain cuts in them. Bottom row: the full island width W predicted by each method, as a bar centred on
HH's chain location (0.0672 and 0.1673, scripts/hh_chain_location.py), so that only the WIDTHS are compared (several of the
methods also misplace the chain; that is a separate error, shown in Figure 7 of the report). Dashed lines: HH's full width
from its own periodic orbits (action difference, DERIVATIONS section 7); dotted: the angle-averaged width (2/pi) W, which is
the gap expected in HH's unlocked tori.

Sources (E = 0.105):
  plain / fitted Toda, 1st and 2nd order: full width in rho from results/reference_comparison_k7.txt (1/5), converted to
      area with HH's twist |d rho/dA|; for 1/8, where only |h_K| is stored (torus_mapping_step2.txt), W = W_HH sqrt(h/h_HH)
      (marked "*": same twist assumed). Plain Toda at first order has no 1/8 resonance at this energy.
  H_ref, 1st and 2nd order: results/second_order_layer_k7.txt.     Torus mapping: results/torus_mapping_step3.txt.
Writes figures/10_torus_mapping/torus_mapping__widths.png.   Usage: .venv/Scripts/python scripts/width_comparison.py
"""
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
TWIST = {"1/5": 0.785, "1/8": 0.758}            # |d rho/dA| of HH's own tori either side (torus_mapping_step3.txt)
HH = {"1/5": dict(A=0.0672, W=0.0332), "1/8": dict(A=0.1673, W=0.0298)}
# method: (label, full width in area for 1/5, for 1/8, flag); None = no such resonance
METHODS = [
    ("plain Toda, 1st-order PT", 0.0009467 / TWIST["1/5"], None, ""),
    ("fitted Toda, 1st-order PT", 0.0086512 / TWIST["1/5"], 0.0298 * np.sqrt(3.9577e-09 / 6.3661e-06), "*"),
    ("fitted Toda, 2nd-order PT", 0.025186 / TWIST["1/5"], 0.0298 * np.sqrt(6.7966e-07 / 6.3661e-06), "*"),
    ("PT about H_ref, 1st order", 0.0342, 0.0282, ""),
    ("PT about H_ref, 2nd order", 0.0309, 0.0259, ""),
    ("torus mapping (Toda toy)", 0.0332, 0.0297, ""),
]
COLS = ["C3", "C1", "C1", "C0", "C0", "C2"]


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import sys
    sys.path.insert(0, str(ROOT))
    from todahh import plotstyle as ps
    ps.use()
    rows = np.load(ROOT / "results" / "hh_rho_area_E0.1050.npz")["rows"]
    h = rows[rows[:, 0] == 0]
    locked = np.array([abs(Fraction(x).limit_denominator(40) - x) < 1e-4 for x in h[:, 1]])
    fig, ax = plt.subplots(2, 2, figsize=(14, 8.4), layout="constrained", gridspec_kw=dict(height_ratios=[1.3, 1]),
                           sharex="col")
    for j, ch in enumerate(("1/5", "1/8")):
        A0, W0 = HH[ch]["A"], HH[ch]["W"]
        lo, hi = A0 - 0.045, A0 + 0.045
        # --- top: HH's tori
        a = ax[0, j]
        s = (h[:, 2] > lo) & (h[:, 2] < hi)
        a.plot(h[s & ~locked, 2], h[s & ~locked, 1], ".", color="k", ms=3.5, label="HH regular tori (numerical)")
        a.plot(h[s & locked, 2], h[s & locked, 1], ".", color="0.65", ms=3.5, label="HH orbits locked in chains")
        a.axhline(1 / int(ch[2:]), color="0.6", lw=0.7, ls=":")
        a.set(ylabel="rotation number ρ about the loop orbit",
              title=f"{ch} chain, HH energy E = 0.105: the gap it cuts in HH's tori")
        a.legend(fontsize=8.5, loc="upper right")
        # --- bottom: predicted widths
        b = ax[1, j]
        for k, ((lab, w5, w8, flag), col) in enumerate(zip(METHODS, COLS)):
            w = w5 if ch == "1/5" else w8
            y = len(METHODS) - 1 - k
            if w is None:
                b.text(A0, y, "no 1/8 resonance at first order", ha="center", va="center", fontsize=8.5, color=col)
                continue
            b.barh(y, w, left=A0 - w / 2, height=0.6, color=col, alpha=0.75)
            b.text(A0 + max(w, 0.002) / 2 + 0.001, y, f"{w:.4f}{flag if ch == '1/8' else ''}  ({w / W0:.2f}× HH)",
                   va="center", fontsize=8.5)
        for a_ in (ax[0, j], b):
            a_.axvline(A0 - W0 / 2, color="k", ls="--", lw=1)
            a_.axvline(A0 + W0 / 2, color="k", ls="--", lw=1)
            a_.axvline(A0 - W0 / np.pi, color="k", ls=":", lw=1)
            a_.axvline(A0 + W0 / np.pi, color="k", ls=":", lw=1)
        b.set(yticks=range(len(METHODS)), yticklabels=[m[0] for m in METHODS][::-1], xlim=(lo, hi),
              ylim=(-0.7, len(METHODS) - 0.3), xlabel="section area enclosed about the loop orbit (HH units)",
              title=f"predicted full island width W, centred on HH's chain (HH: {W0:.4f})")
    ax[1, 1].text(0.99, -0.22, "* 1/8: from |h_K| with HH's twist assumed", transform=ax[1, 1].transAxes,
                  ha="right", fontsize=8.5)
    ax[0, 0].plot([], [], "k--", lw=1, label="HH full width (its periodic orbits)")
    ax[0, 0].plot([], [], "k:", lw=1, label="(2/π) × that: expected gap in tori")
    ax[0, 0].legend(fontsize=8.5, loc="upper right")
    fig.suptitle("Island widths: perturbation theory about Toda's tori makes the chains far too thin; "
                 "torus mapping gets them right (section x = 0, p_x > 0)", fontsize=12)
    fig.savefig(ps.figpath("torus_mapping__widths.png"))


if __name__ == "__main__":
    main()

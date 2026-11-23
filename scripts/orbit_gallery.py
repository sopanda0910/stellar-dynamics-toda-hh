"""Item 6: what trapped, sticky and chaotic orbits look like in real space.

Uses the example orbits chosen in explorer/maps.json (scripts/export_explorer.py)
and draws each in (x, y) with its section points underneath.
Writes figures/orbit_gallery_E<E>.png for a low and a high energy.
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh import integrate, start_on_x0, phi_hh  # noqa: E402

KIND_COLOUR = {"trapped": "#23784f", "sticky": "#c96a12", "chaotic": "#1b2430"}


def gallery(m, T=600.0):
    E, ps = m["E"], m["presets"]
    fig, ax = plt.subplots(2, len(ps), figsize=(3.2 * len(ps), 6.6),
                           gridspec_kw={"height_ratios": [1.15, 1]})
    xs = np.linspace(-1, 1, 500)
    X, Y = np.meshgrid(xs, xs)
    for c, p in enumerate(ps):
        w0 = start_on_x0(E, p["y"], p["py"], phi_hh)
        sol = integrate(w0, T, pot="hh", n_out=int(T * 20))
        col = KIND_COLOUR[p["kind"]]
        a = ax[0, c]
        a.contour(X, Y, phi_hh(X, Y), levels=[E], colors="0.6", linewidths=0.8)
        a.plot(sol.y[0], sol.y[1], "-", color=col, lw=0.35, alpha=0.8)
        a.set_aspect("equal"); a.set_xlim(-0.95, 0.95); a.set_ylim(-0.6, 1.0)
        a.set_title(p["label"], fontsize=8.5)
        a.set_xticks([]); a.set_yticks([])
        b = ax[1, c]
        long = integrate(w0, 6000.0, pot="hh")
        ev = long.y_events[0]
        b.plot(ev[:, 1], ev[:, 3], ",", color=col)
        b.plot(p["y"], p["py"], "+", color="k", ms=8)
        b.set_xlim(m["y0"], m["y1"]); b.set_ylim(m["p0"], m["p1"])
        b.set_xlabel("y", fontsize=8); b.tick_params(labelsize=7)
    ax[1, 0].set_ylabel("p_y")
    fig.suptitle(f"Hénon–Heiles orbits at E = {E}: real space (top, t ≤ {T:g}) "
                 f"and section x=0 (bottom, t ≤ 6000)")
    fig.tight_layout()
    out = ROOT / "figures" / f"orbit_gallery_E{E}.png"
    fig.savefig(out, dpi=130)
    print("wrote", out)


def main():
    d = json.loads((ROOT / "explorer" / "maps.json").read_text())
    want = [float(a) for a in sys.argv[1:]] or [0.125, 0.155]
    for m in d["maps"]:
        if any(abs(m["E"] - e) < 1e-9 for e in want):
            gallery(m)


if __name__ == "__main__":
    main()

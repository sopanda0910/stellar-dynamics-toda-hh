"""Item 6: what trapped, sticky and chaotic orbits look like in real space.

Uses the example orbits chosen in explorer/maps.json (scripts/export_explorer.py)
and draws each in (x, y) with its section points underneath.

Two steps:
  compute(m)  integrates each example orbit (DOP853, rtol 1e-11): t <= 600 sampled
              densely for the real-space trace, t <= 6000 for the section points;
              cached in results/orbit_gallery_E<E>.npz (~1 min per energy).
  plot(m)     draws the figure from that cache, with the island / sea geometry
              of the chaos map underneath the section panels.
Usage: python scripts/orbit_gallery.py [E ...]   (default 0.125 0.155)
       python scripts/orbit_gallery.py --recompute [E ...]
Writes figures/08_stickiness/orbit_gallery_E<E>__{regular,chaotic}.png
"""
import json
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
from todahh import integrate, start_on_x0, phi_hh  # noqa: E402
from todahh.sea import load, SeaGeometry           # noqa: E402
from todahh import plotstyle as ps                 # noqa: E402

KIND_COLOUR = {"trapped": "#23784f", "sticky": "#c96a12", "chaotic": "#1b2430"}
KIND_LABEL = {"trapped": "regular orbit, trapped in an island (a KAM torus)",
              "sticky": "chaotic orbit launched at the start of a long sticky episode",
              "chaotic": "chaotic orbit launched deep in the sea"}
T_SPACE, T_SECTION = 600.0, 6000.0


def cache_file(E):
    return ROOT / "results" / f"orbit_gallery_E{E:.5f}.npz"


def compute(m):
    E = m["E"]
    out = {}
    for c, p in enumerate(m["presets"]):
        w0 = start_on_x0(E, p["y"], p["py"], phi_hh)
        sol = integrate(w0, T_SPACE, pot="hh", n_out=int(T_SPACE * 20))
        long = integrate(w0, T_SECTION, pot="hh")
        ev = long.y_events[0]
        out[f"xy{c}"] = sol.y[:2].astype(np.float32)
        out[f"sec{c}"] = ev[:, [1, 3]]
    np.savez_compressed(cache_file(E), **out)
    print("cached", cache_file(E))


def title(p):
    lab = p["label"]
    if p["kind"] == "trapped":
        return "REGULAR (trapped)\n" + lab.split(": ", 1)[1]
    if p["kind"] == "sticky":
        t, isl = lab.split("~")[1].split(" time units at ")
        return f"STICKY CHAOTIC\nstuck ~{t} time units at {isl}"
    return "CHAOTIC\nmiddle of the sea"


def plot(m):
    """Two figures per energy: orbit_gallery_E<E>__regular.png (orbits trapped in islands) and
    orbit_gallery_E<E>__chaotic.png (sticky chaotic orbits and a chaotic orbit from the open sea)."""
    E, pres = m["E"], m["presets"]
    c = np.load(cache_file(E))
    d, cm = load(E)
    geo = SeaGeometry(cm, d["component"])
    ps.use()
    xs = np.linspace(-1, 1, 500)
    X, Y = np.meshgrid(xs, xs)
    bg = np.full(geo.shape + (3,), 1.0)
    bg[geo.mask & geo.comp] = 0.95
    bg[geo.obstacle] = 0.82
    ext = [geo.Y.min(), geo.Y.max(), geo.PY.min(), geo.PY.max()]
    groups = [("regular", ["trapped"],
               "Regular orbits trapped in the islands of the section (KAM tori)"),
              ("chaotic", ["sticky", "chaotic"],
               "Chaotic orbits: two sticky ones launched next to an island, and one from the open sea")]
    for tag, kinds, question in groups:
        ks = [k for k, p in enumerate(pres) if p["kind"] in kinds]
        n = len(ks)
        fig, ax = plt.subplots(2, n, figsize=(3.0 * n + 0.6, 7.6), layout="constrained", squeeze=False,
                               gridspec_kw={"height_ratios": [1.1, 1]})
        for col, k in enumerate(ks):
            p = pres[k]
            colour = KIND_COLOUR[p["kind"]]
            a = ax[0, col]
            a.contour(X, Y, phi_hh(X, Y), levels=[E], colors="0.55", linewidths=0.8)
            xy = c[f"xy{k}"]
            a.plot(xy[0], xy[1], "-", color=colour, lw=0.35, alpha=0.8)
            a.set_aspect("equal"); a.set_xlim(-0.95, 0.95); a.set_ylim(-0.6, 1.0)
            a.set_title(title(p), fontsize=9)
            a.set_xlabel("x", fontsize=8.5); a.tick_params(labelsize=7)
            a.grid(False)
            b = ax[1, col]
            b.imshow(bg, origin="lower", extent=ext, aspect="auto", interpolation="nearest")
            sec = c[f"sec{k}"]
            b.plot(sec[:, 0], sec[:, 1], ".", ms=1.2, color=colour, mew=0)
            b.plot(p["y"], p["py"], "+", color="m", ms=10, mew=1.5)
            b.set_xlim(m["y0"], m["y1"]); b.set_ylim(m["p0"], m["p1"])
            b.set_xlabel(ps.SECTION_Y, fontsize=8); b.tick_params(labelsize=7)
            b.grid(False)
        ax[0, 0].set_ylabel("y", fontsize=8.5)
        ax[1, 0].set_ylabel(ps.SECTION_PY)
        handles = [Line2D([], [], color=KIND_COLOUR[k], lw=2, label=KIND_LABEL[k]) for k in kinds]
        handles += [Line2D([], [], color="0.55", lw=1, label="zero-velocity curve Φ_HH(x, y) = E (top)"),
                    Line2D([], [], ls="", marker="+", color="m", ms=9, mew=1.5,
                           label="launch point on the section (bottom)"),
                    Patch(color="0.82", label="regular islands of the chaos map (bottom)"),
                    Patch(color="0.95", label="main chaotic sea (bottom)")]
        fig.legend(handles=handles, loc="outside lower center", ncol=3, fontsize=8.5, frameon=False)
        fig.suptitle(f"{question}.  Hénon–Heiles, HH energy E = {E}, numerical orbits\n"
                     f"top: orbit in the (x, y) plane for t ≤ {T_SPACE:g};  bottom: its crossings of the "
                     f"section x = 0, p_x > 0 for t ≤ {T_SECTION:g}  (islands numbered by area, 1 = largest)",
                     fontsize=10.5)
        out = ps.figpath(f"orbit_gallery_E{E}__{tag}.png")
        fig.savefig(out, dpi=130, bbox_inches="tight")
        plt.close(fig)
        print("wrote", out)


def main():
    args = sys.argv[1:]
    recompute = "--recompute" in args
    want = [float(a) for a in args if a != "--recompute"] or [0.125, 0.155]
    d = json.loads((ROOT / "explorer" / "maps.json").read_text())
    for m in d["maps"]:
        if any(abs(m["E"] - e) < 1e-9 for e in want):
            if recompute or not cache_file(m["E"]).exists():
                compute(m)
            plot(m)


if __name__ == "__main__":
    main()

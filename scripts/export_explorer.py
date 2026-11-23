"""Build explorer/maps.json for the interactive orbit explorer
(explorer/index.html) from the cached chaos maps and long-orbit runs."""
import base64
import json
import sys
from pathlib import Path

import numpy as np
from scipy import ndimage

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from todahh.sea import load, SeaGeometry   # noqa: E402
from stickiness import excursions, ENERGIES, CORE_Q  # noqa: E402

MIN_ISLAND_PX = 4   # smaller "islands" are classification noise
NEAR_PX = 3         # within this many pixels of an island counts as "near" it


def b64(a):
    return base64.b64encode(np.ascontiguousarray(a, dtype=np.uint8).tobytes()).decode()


def export_energy(E):
    d, cm = load(E)
    geo = SeaGeometry(cm, d["component"])
    n = geo.shape[0]

    ls = cm["log_sali"]
    grid = np.where(geo.mask, np.clip(np.rint((ls + 12) / 12 * 250), 0, 250), 255)

    # relabel islands by size (1 = largest), drop specks
    sizes = geo.island_sizes()
    order = np.argsort(-sizes)
    relabel = np.zeros(geo.n_islands + 1, dtype=int)
    k = 0
    for old in order:
        if sizes[old] < MIN_ISLAND_PX or k >= 254:
            continue
        k += 1
        relabel[old + 1] = k
    isl = relabel[geo.islands]
    near = np.where(geo.dist <= NEAR_PX, relabel[geo.near], 0)
    near = np.where(isl > 0, isl, near)

    allowed_area = geo.mask.sum()
    presets = []
    centres = geo.island_centres()
    for old in order[:3]:
        if relabel[old + 1] == 0:
            continue
        y, py, depth = centres[old]
        frac = sizes[old] / allowed_area
        presets.append(dict(kind="trapped", label=f"Trapped: island {relabel[old + 1]} centre",
                            y=float(y), py=float(py),
                            note=f"Deepest point of island {relabel[old + 1]} "
                                 f"({frac:.1%} of the section): a torus well inside the island, "
                                 "far from its chaotic edge."))
    if len(order) and relabel[order[0] + 1]:
        # a fatter tube in the biggest island: halfway from its centre to its edge
        old = order[0]
        inner = ndimage.distance_transform_edt(geo.obstacle)
        sel = (geo.islands == old + 1) & (np.abs(inner - centres[old][2] / 2) < 1)
        if sel.any():
            i, j = np.argwhere(sel)[0]
            presets.append(dict(kind="trapped", label=f"Trapped: island 1, thick tube",
                                y=float(geo.Y[i, j]), py=float(geo.PY[i, j]),
                                note="Halfway between the centre and the edge of the largest island: "
                                     "a fatter torus around the same periodic orbit."))

    # sticky: starts of the longest excursions, distinct islands
    thr = np.quantile(geo.dist[geo.comp], CORE_Q)
    core = geo.comp & (geo.dist >= thr)
    ex = sorted(excursions(d, geo, core), key=lambda e: -(e[2] - e[1]))
    used = set()
    for (orb, t0, t1, lab, seg) in ex:
        lab_new = int(relabel[lab]) if lab else 0
        if lab_new in used or len(seg) < 2:
            continue
        used.add(lab_new)
        y, py = float(d["y"][seg[0]]), float(d["py"][seg[0]])
        presets.append(dict(kind="sticky", label=f"Sticky: ~{t1 - t0:.0f} time units at island {lab_new}",
                            y=y, py=py,
                            note=f"Start of the longest trapping episode found next to island {lab_new} "
                                 f"in the long runs ({t1 - t0:.0f} time units). Chaotic orbits diverge, "
                                 "so the replay matches the stored orbit only for a while; it is still sticky."))
        if len(used) >= 2:
            break

    # chaotic: deepest point of the sea
    dd = np.where(core, geo.dist, -1)
    i, j = np.unravel_index(dd.argmax(), dd.shape)
    presets.append(dict(kind="chaotic", label="Chaotic: middle of the sea",
                        y=float(geo.Y[i, j]), py=float(geo.PY[i, j]),
                        note="The point of the chaotic sea farthest from every island."))

    return dict(E=float(E), n=int(n), regular_fraction=float(cm["regular_fraction"]),
                y0=float(geo.Y[0, 0]), y1=float(geo.Y[0, -1]),
                p0=float(geo.PY[0, 0]), p1=float(geo.PY[-1, 0]),
                grid=b64(grid), islands=b64(isl), near=b64(near), presets=presets)


def main():
    maps = []
    for E in ENERGIES:
        try:
            maps.append(export_energy(E))
            print(f"E={E}: {len(maps[-1]['presets'])} presets", flush=True)
        except FileNotFoundError:
            print(f"E={E}: data missing, skipped")
    out = ROOT / "explorer" / "maps.json"
    out.write_text(json.dumps(dict(energies=[m["E"] for m in maps], maps=maps)))
    print("wrote", out, f"{out.stat().st_size / 1024:.0f} KB")


if __name__ == "__main__":
    main()

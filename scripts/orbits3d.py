"""Orbit catalogue for the 3D viewer (explorer3d/).

For each E:
 * trapped orbits: launched at the deepest point of each HH island (from the
   cached SALI map). Each is classified by the set of section islands it
   visits (an m-island chain = one resonance) and by its NAFF frequency ratio
   omega_x : omega_y; whether it circulates (mean angular momentum != 0) or
   librates. Symmetric copies (same chain) are dropped.
 * chaotic orbits that hop between resonances: fresh chaotic orbits are
   integrated, every section crossing is labelled by the resonance whose
   reference torus (launched just inside the island edge) it is hugging: a
   40-unit window is 'stuck to R' when >= 95% of its samples lie in R's
   torus voxels in (x, y, theta_p). Windows containing long sticky episodes
   at >= 2 different resonances are kept; each sample carries its label
   (0 = open sea). (Section-distance labels fail: the sea is only ~3 px wide.)

Writes explorer3d/orbits3d.json
"""
import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy import ndimage
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from todahh.sea import load, SeaGeometry  # noqa: E402
from todahh.potentials import phi_hh, force_hh, make_rhs  # noqa: E402
from todahh.freq import naff  # noqa: E402

ENERGIES = [0.125, 0.155]
MIN_ISLAND_PX = 4
NEAR_PX = 2.5
T_TRAPPED, DT_OUT = 400.0, 0.08
STICK_T = 120.0       # a sticky episode lasts at least this long
N_CHAOTIC, T_CHAOTIC = 24, 8000.0
WINDOW_MAX = 2400.0
RHS = make_rhs(force_hh)


def start(E, y, py):
    ke = 2 * (E - phi_hh(0.0, y)) - py * py
    return np.array([0.0, y, np.sqrt(max(ke, 0.0)), py])


def run(w0, T, dt=DT_OUT):
    def ev(t, w):
        return w[0]
    ev.direction = 1
    t = np.arange(0.0, T, dt)
    s = solve_ivp(RHS, (0, t[-1]), w0, method="DOP853", rtol=1e-11, atol=1e-12,
                  t_eval=t, events=ev)
    return s.t, s.y, s.t_events[0], s.y_events[0]


def ratio_label(w):
    """omega_x : omega_y of the dominant NAFF lines, as a small rational."""
    t, z = w
    dt = t[1] - t[0]
    fx = abs(naff(z[0] + 1j * z[2], dt, n_freq=1)[0][0])
    fy = abs(naff(z[1] + 1j * z[3], dt, n_freq=1)[0][0])
    fr = Fraction(fx / fy).limit_denominator(9)
    return fx, fy, f"{fr.numerator}:{fr.denominator}"


def pack(t, z, state=None, step=1):
    out = dict(t0=round(float(t[0]), 3), dt=round(float(t[step] - t[0]), 4),
               x=np.round(z[0, ::step], 4).tolist(), y=np.round(z[1, ::step], 4).tolist(),
               px=np.round(z[2, ::step], 4).tolist(), py=np.round(z[3, ::step], 4).tolist())
    if state is not None:
        out["s"] = np.asarray(state)[::step].astype(int).tolist()
    return out


PD_NOTE = ("A loop orbit after its period-doubling (at E ~ 0.150): the island centre is now an orbit that "
           "closes after two circuits, so the loop island has split into two and the torus wraps twice.")


# ---- voxel occupancy in the energy-surface coordinates (x, y, theta_p)
NV = (26, 26, 36)
VOX_WIN, VOX_STEP, VOX_IN = 40.0, 10.0, 0.95


def voxels(z, box):
    th = np.arctan2(z[3], z[2])
    ix = np.clip(((z[0] - box[0]) / (box[1] - box[0]) * NV[0]).astype(int), 0, NV[0] - 1)
    iy = np.clip(((z[1] - box[2]) / (box[3] - box[2]) * NV[1]).astype(int), 0, NV[1] - 1)
    it = np.clip(((th + np.pi) / (2 * np.pi) * NV[2]).astype(int), 0, NV[2] - 1)
    return ix, iy, it


def occupancy(z, box):
    occ = np.zeros(NV, bool)
    occ[voxels(z, box)] = True
    # dilate by one voxel (theta_p is periodic)
    pad = np.concatenate([occ[..., -1:], occ, occ[..., :1]], -1)
    return ndimage.binary_dilation(pad, np.ones((3, 3, 3)))[..., 1:-1]


def overlap(a, b):
    return (a & b).sum() / min(a.sum(), b.sum())


def section_clusters(ze, geo):
    """Number of separate clusters of an orbit's section points (= islands in its chain)."""
    occ = np.zeros(geo.shape, bool)
    i, j = geo.pixel(ze[:, 1], ze[:, 3])
    occ[i, j] = True
    occ = ndimage.binary_dilation(occ, np.ones((5, 5)))
    return ndimage.label(occ, np.ones((3, 3)))[1]


def trapped_orbits(E, geo, box, cm):
    sizes = geo.island_sizes()
    centres = geo.island_centres()
    inner = ndimage.distance_transform_edt(geo.obstacle)
    ls = np.where(geo.mask, cm["log_sali"], -np.inf)
    order = np.argsort(-sizes)
    total = geo.mask.sum()
    chains, orbits, occs = [], [], []
    for k in order:
        if sizes[k] < MIN_ISLAND_PX:
            continue
        y, py, depth = centres[k]
        # long run of the centre torus: island count and a size yardstick
        t, z, te, ze = run(start(E, y, py), 2500.0)
        m = section_clusters(ze, geo)
        occ_c = occupancy(z, box)
        # reference torus near the island edge (where sticky orbits linger):
        # the most regular pixel in a thin shell, moving inward if that torus
        # turns out to be a chaotic layer (much bigger than the centre torus)
        occ = None
        for lo, hi in ((1.5, 2.5), (2.5, 3.5), (3.5, 5.0), (5.0, 1e9)):
            sel = (geo.islands == k + 1) & (inner >= lo) & (inner <= hi)
            if not sel.any():
                continue
            a, b = np.unravel_index(np.argmax(np.where(sel, ls, -np.inf)), ls.shape)
            _, z_e, _, _ = run(start(E, geo.Y[a, b], geo.PY[a, b]), 600.0)
            o = occupancy(z_e, box)
            if o.sum() <= 2.5 * occ_c.sum():
                occ = o
                break
        if occ is None:
            occ = occ_c
        if any(overlap(occ, o) > 0.7 for o in occs):
            continue   # same resonance as an island already catalogued
        keep = t <= T_TRAPPED
        t, z = t[keep], z[:, keep]
        L = z[0] * z[3] - z[1] * z[2]
        circ = abs(L.mean()) > 0.3 * np.abs(L).mean()
        fx, fy, rat = ratio_label((t, z))
        area = sizes[k] / total
        sense = "anticlockwise" if L.mean() > 0 else "clockwise"
        if circ and m == 1:
            name = f"Loop, {sense}"
            note = ("Circulates around the centre in one sense; the section island is the big loop island. "
                    "In real space it fills a triangular annulus.")
        elif circ and m == 2:
            name = f"Period-doubled loop, {sense}"
            note = PD_NOTE
        elif m == 1:
            side = "upper" if py > 0 else "lower"
            name = f"Libration ({side} island)"
            note = ("Does not circulate: it oscillates back and forth around one of the three straight-line "
                    "orbits along the triangle's symmetry axes (the stable triple family). "
                    "In Toda this is the 1:1 resonance at I = 0.")
        else:
            name = f"{m}-island resonance" + (f", {sense}" if circ else "")
            note = (f"A resonance: the orbit visits {m} islands of the section in turn, so it nearly closes "
                    f"after {m} crossings and wobbles slowly around that closed orbit."
                    + (" It circulates, so it is a resonance inside the loop family." if circ else ""))
        cid = len(chains) + 1
        occs.append(occ)
        chains.append(dict(id=cid, name=name, m=int(m), circulating=bool(circ),
                           area=round(float(area), 4), wx=round(fx, 5), wy=round(fy, 5)))
        orbits.append(dict(kind="trapped", chain=cid, name=name, note=note,
                           y0=round(float(y), 4), py0=round(float(py), 4), **pack(t, z)))
        print(f"  E={E}: {name:36s} island {k + 1} size={sizes[k]:.0f} m={m} wx/wy={fx / fy:.4f}",
              flush=True)
        if len(chains) >= 8:
            break
    return chains, orbits, occs


def label_windows(t, z, occs, box):
    """Per-sample resonance label: a window counts as stuck to resonance c when
    >= VOX_IN of its samples lie in c's (dilated) edge-torus voxels."""
    ix, iy, it = voxels(z, box)
    dt = t[1] - t[0]
    w, st = int(VOX_WIN / dt), int(VOX_STEP / dt)
    lab = np.zeros(len(t), int)
    inside = [o[ix, iy, it] for o in occs]
    for s0 in range(0, len(t) - w, st):
        fr = [v[s0:s0 + w].mean() for v in inside]
        c = int(np.argmax(fr))
        if fr[c] >= VOX_IN:
            seg = lab[s0:s0 + w]
            lab[s0:s0 + w] = np.where(seg == 0, c + 1, seg)
    return lab


def chaotic_orbits(E, geo, occs, chains, box, rng):
    """Chaotic orbits with sticky episodes at >= 2 different resonances."""
    core = geo.comp & (geo.dist >= np.quantile(geo.dist[geo.comp], 0.5))
    ii, jj = np.nonzero(core)
    picks = rng.choice(len(ii), N_CHAOTIC, replace=False)
    cname = {c["id"]: c["name"] for c in chains}
    found = []
    for n, p in enumerate(picks):
        t, z, _, _ = run(start(E, geo.Y[ii[p], jj[p]], geo.PY[ii[p], jj[p]]), T_CHAOTIC)
        lab = label_windows(t, z, occs, box)
        edges = np.flatnonzero(np.diff(np.r_[0, lab, 0]))
        runs = [(edges[a], edges[a + 1]) for a in range(len(edges) - 1)]
        runs = [(a, b, lab[a]) for a, b in runs if lab[a]]
        merged = []
        for a, b, L in runs:   # bridge gaps shorter than one window
            if merged and merged[-1][2] == L and t[a] - t[merged[-1][1] - 1] < VOX_WIN:
                merged[-1] = (merged[-1][0], b, L)
            else:
                merged.append((a, b, L))
        eps = [(t[a], t[b - 1], int(L)) for a, b, L in merged if t[b - 1] - t[a] >= STICK_T]
        best = None
        for a in range(len(eps)):
            for b in range(a + 1, len(eps)):
                if eps[b][2] != eps[a][2] and eps[b][1] - eps[a][0] <= WINDOW_MAX:
                    score = (eps[a][1] - eps[a][0]) + (eps[b][1] - eps[b][0])
                    if best is None or score > best[0]:
                        best = (score, eps[a], eps[b])
        print(f"  E={E}: chaotic #{n}: {len(eps)} episodes "
              f"{[(cname[e[2]], round(e[1] - e[0])) for e in eps][:6]}", flush=True)
        if best is None:
            continue
        _, ea, eb = best
        t0, t1 = max(ea[0] - 60, 0), min(eb[1] + 60, t[-1])
        sel = (t >= t0) & (t <= t1)
        found.append((best[0], dict(
            kind="hopping", name=f"Hops: {cname[ea[2]]} → {cname[eb[2]]}",
            note=(f"Chaotic. Hugs the {cname[ea[2]]} torus for {ea[1] - ea[0]:.0f} time units, "
                  f"then the {cname[eb[2]]} torus for {eb[1] - eb[0]:.0f}. "
                  "Colour shows which resonance it is stuck to at each moment; grey is the open chaotic sea."),
            episodes=[[round(e[0] - t0, 1), round(e[1] - t0, 1), e[2]] for e in (ea, eb)],
            **pack(t[sel] - t0, z[:, sel], state=lab[sel]))))
    found.sort(key=lambda f: -f[0])
    out, pairs = [], set()
    for _, o in found:
        key = tuple(sorted(e[2] for e in o["episodes"]))
        if key not in pairs:
            pairs.add(key)
            out.append(o)
        if len(out) >= 4:
            break
    return out


def open_sea_orbit(E, geo, rng):
    core = geo.comp & (geo.dist >= np.quantile(geo.dist[geo.comp], 0.9))
    ii, jj = np.nonzero(core)
    p = rng.integers(len(ii))
    t, z, _, _ = run(start(E, geo.Y[ii[p], jj[p]], geo.PY[ii[p], jj[p]]), T_TRAPPED)
    return dict(kind="chaotic", name="Chaotic sea", chain=0,
                note="Starts in the middle of the chaotic sea, far from every island.",
                **pack(t, z, state=np.zeros(len(t))))


def main():
    rng = np.random.default_rng(3)
    out = []
    for E in ENERGIES:
        d, cm = load(E)
        geo = SeaGeometry(cm, d["component"])
        ymin, ymax = geo.Y[geo.mask].min(), geo.Y[geo.mask].max()
        xr = np.sqrt(2 * E) * 1.15
        box = (-xr, xr, ymin - 0.05, ymax + 0.05)
        chains, orbits, occs = trapped_orbits(E, geo, box, cm)
        hops = chaotic_orbits(E, geo, occs, chains, box, rng)
        orbits += hops + [open_sea_orbit(E, geo, rng)]
        out.append(dict(E=E, regular_fraction=round(float(cm["regular_fraction"]), 3),
                        chains=chains, orbits=orbits))
    dst = ROOT / "explorer3d" / "orbits3d.json"
    dst.parent.mkdir(exist_ok=True)
    dst.write_text(json.dumps(dict(energies=out), separators=(",", ":")))
    print("wrote", dst, f"{dst.stat().st_size / 1e6:.2f} MB")


if __name__ == "__main__":
    main()

"""Orbit data for the resonance-overlap animation (docs/resonance_overlap/animation/), which follows the steps of
docs/resonance_overlap/README.md. All orbits are HH, integrated numerically (DOP853).

  E = 0.105 (chains separated, s(1/5, 1/8) = 0.32)
    torus     a surviving torus between the 1/5 and 1/8 chains
    in 1/5    trapped in the 1/5 islands (25% of the way from a stable to an unstable 5-periodic point)
    X 1/5     started 1e-5 from an unstable 5-periodic point: chaotic, but held in a thin layer by the tori either side
    in 1/8    trapped in the 1/8 islands (12% of the way)
  E = 0.125 (chains overlap, s(1/5, 1/8) = 0.85)
    X 1/5     the same start next to the 1/5 X point: now nothing walls it in
    chaotic   the orbit of torus_mapping__chaotic_orbit.png, which moves from resonance to resonance

Context per energy:
- the predicted overlap zone (pixels of overlap_chaos_map.py's theory class 3);
- HH's chaotic pixels (SALI map);
- the 1/5, 2/13 and 1/8 bands from torus mapping (fitted-torus band edges);
- other HH orbits (chirikov_sequence.pkl);
- the zero-velocity curve.

Writes docs/resonance_overlap/animation/data.json (index.html there fetches it).   Usage: .venv/Scripts/python scripts/overlap_animation_data.py
"""
import json
import pickle
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
import animation_data as ad  # noqa: E402
import overlap_chaos_map as ocm  # noqa: E402
from overlap_vs_chaos import orbit_points  # noqa: E402
from todahh.potentials import phi_hh  # noqa: E402

ENERGIES = (0.105, 0.125)
S15_18 = {0.105: 0.32, 0.125: 0.85}           # s(1/5, 1/8) from torus mapping (resonance_overlap_map.py)


def x_point(E, chain="1-5", q=5, eps=1e-5):
    R = pickle.loads((ROOT / "results" / f"hh_chain_continuation_{chain}.pkl").read_bytes())["hyperbolic"]
    Ek = min(R, key=lambda e: abs(e - E))
    return orbit_points(R[Ek]["z"], q, E)[0] + eps


def bands(E):
    D = pickle.loads((ROOT / "results" / "resonance_overlap_curves.pkl").read_bytes())
    return {n: {"outer": np.round(D[(E, n)]["band_out"], 4).tolist(), "inner": np.round(D[(E, n)]["band_in"], 4).tolist()}
            for n in ("1/5", "2/13", "1/8") if (E, n) in D}


def pixels(E):
    """Cell centres of the predicted overlap zone (theory class 3) and of HH's chaotic pixels, plus the cell size."""
    Y, PY, mask, T = ocm.theory_map(E)
    cm = np.load(ROOT / "results" / f"chaosmap_hh_E{E:.5f}_n120_T3000.npz")
    ch = cm["chaotic"].astype(bool) & mask
    pick = lambda m: np.round(np.c_[Y[m], PY[m]], 4).tolist()
    return dict(zone=pick(mask & (T == 3)), hh=pick(ch), dy=float(Y[0, 1] - Y[0, 0]), dpy=float(PY[1, 0] - PY[0, 0]))


def main():
    seq = pickle.loads((ROOT / "results" / "chirikov_sequence.pkl").read_bytes())
    d = min(seq, key=lambda x: abs(x["E"] - 0.105))
    between = sorted([o for o in d["orbits"] if o["kind"] == "torus" and 0.14 < o["rho"] < 0.18],
                     key=lambda o: abs(o["rho"] - 0.16))
    tor = between[0]
    orbits = [
        ad.orbit("A torus between the chains", 0.105, (tor["y0"], 0.0), 3000.0,
                 "Step 1. At E = 0.105 the 1/5 and 1/8 chains are far apart (s = 0.32). Between them the Toda tori survive: "
                 "this orbit circles the loop orbit with an irrational rotation number, its crossings trace one closed "
                 "curve, and ρ stays constant. Tori like this are the walls between resonances."),
        ad.orbit("Trapped in the 1/5 chain", 0.105, ad.trapped_start(0.105, "1-5", 5), 3000.0,
                 "Step 0. Inside the 1/5 islands: radial and angular motion are phase-locked. The crossings ring the 5 "
                 "islands in turn, the orbit is a 5-fold rosette, and ρ is pinned at exactly 1/5."),
        ad.orbit("Started at the 1/5 X point", 0.105, x_point(0.105), 6000.0,
                 "Step 1. Started next to the unstable point between two 1/5 islands. The orbit is chaotic, but it can only "
                 "spread along the separatrix: the tori just inside and outside the chain wall it in, so it stays in a "
                 "thin layer round the islands and ρ never leaves 1/5."),
        ad.orbit("Trapped in the 1/8 chain", 0.105, ad.trapped_start(0.105, "1-8", 8, frac=0.12), 3000.0,
                 "Step 0. The same in the 1/8 islands: 8 islands, an 8-fold rosette, ρ pinned at 1/8."),
        ad.orbit("Started at the 1/5 X point, E = 0.125", 0.125, x_point(0.125), 20000.0,
                 "Step 2. The same start next to the 1/5 X point, at E = 0.125. The chains have widened until they overlap "
                 "(s = 0.85): the walls are gone. The separatrix layer now connects to the 2/13 and 1/8 chains and to "
                 "the outer sea. Between t ≈ 2000 and 10000 the orbit leaves the 1/5 chain and wanders past the 2/13 chain (ρ down to 0.15, against 0.191–0.202 at E = 0.105) before being recaptured: the islands are sticky, but no torus stops it any more."),
        ad.orbit("Chaotic orbit in the overlap zone", 0.125, (-0.0845, 0.0), 40000.0,
                 "Step 6. One orbit in the overlap zone, long run. It sticks to one resonance for hundreds to thousands "
                 "of time units (ρ flat at 1/5, 2/13 or 1/8, a rosette of that order in x–y), then slides to the next "
                 "or out into the outer sea (ρ ≈ 0) and back. Its crossings fill the predicted overlap zone."),
    ]
    data = dict(orbits=orbits, s=S15_18,
                background={str(E): ad.background(E) for E in ENERGIES},
                theory={str(E): bands(E) for E in ENERGIES},
                pixels={str(E): pixels(E) for E in ENERGIES},
                boundary={str(E): np.round(np.c_[np.linspace(-0.6, 0.9, 300), np.sqrt(np.maximum(
                    2 * (E - phi_hh(0, np.linspace(-0.6, 0.9, 300))), 0))], 4).tolist() for E in ENERGIES},
                zvc={str(E): ad.zero_velocity_curve(E) for E in ENERGIES})
    out = ROOT / "docs" / "resonance_overlap" / "animation"
    out.mkdir(parents=True, exist_ok=True)
    (out / "data.json").write_text(json.dumps(data, separators=(",", ":"), ensure_ascii=False), encoding="utf-8")
    print(f"wrote {out / 'data.json'} ({(out / 'data.json').stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    ocm.low_priority()
    main()

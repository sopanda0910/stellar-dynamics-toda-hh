"""Orbit data for the interactive animation (r_updates/animation/): four HH orbits (numerical, DOP853), with the island
chains from torus mapping and a background section for context.

  regular  E = 0.115: a torus between the 1/5 and 1/8 chains (from chirikov_sequence.pkl: regular, 1/8 < rho < 1/5)
  in 1/5   E = 0.115: trapped in the 1/5 islands (a quarter of the way from a stable to an unstable 5-periodic point)
  in 1/8   E = 0.115: trapped in the 1/8 islands (12% of the way: at 25% it falls into the separatrix layer)
  chaotic  E = 0.125: the orbit of torus_mapping__chaotic_orbit.png, which visits both chains
Each orbit: (x, y) every DT time units, its crossings of x = 0 with p_x > 0 (time, y, p_y) and the running rotation number
about the loop orbit (mean over 24 crossings). Coordinates are rounded to 1e-4.
Writes r_updates/animation/data.js (const DATA = {...}).   Usage: .venv/Scripts/python scripts/animation_data.py
"""
import json
import pickle
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from todahh.potentials import phi_hh, force_hh  # noqa: E402
from overlap_vs_chaos import loop_centre, orbit_points  # noqa: E402

DT = 0.2
WIN = 24


def rhs(t, w):
    fx, fy = force_hh(w[0], w[1])
    return [w[2], w[3], fx, fy]


def integrate(E, y0, py0, t_end):
    ev = lambda t, w: w[0]
    ev.direction = 1
    w0 = [0, y0, np.sqrt(2 * (E - phi_hh(0, y0)) - py0 ** 2), py0]
    s = solve_ivp(rhs, (0, t_end), w0, method="DOP853", rtol=1e-11, atol=1e-12, events=ev,
                  t_eval=np.arange(0, t_end, DT))
    k = s.t_events[0] > 1e-6
    return s, s.t_events[0][k], s.y_events[0][k][:, [1, 3]]


def trapped_start(E, chain, q, frac=0.25):
    """A fraction frac of the way from a stable q-periodic point of the chain to the nearest unstable one (inside the
    island, short of its chaotic separatrix layer; checked by the running rotation number staying at 1/q)."""
    pts = {}
    for kind in ("elliptic", "hyperbolic"):
        R = pickle.loads((ROOT / "results" / f"hh_chain_continuation_{chain}.pkl").read_bytes())[kind]
        Ek = min(R, key=lambda e: abs(e - E))
        pts[kind] = orbit_points(R[Ek]["z"], q, E)
    ze = pts["elliptic"][0]
    zh = pts["hyperbolic"][np.argmin(np.hypot(*(pts["hyperbolic"] - ze).T))]
    return ze + frac * (zh - ze)


def orbit(label, E, z0, t_end, note):
    s, tc, C = integrate(E, z0[0], z0[1], t_end)
    yc = loop_centre(E)
    d = np.diff(np.unwrap(np.arctan2(C[:, 1], C[:, 0] - yc))) / (2 * np.pi)
    rho = np.abs(np.convolve(d, np.ones(WIN) / WIN, mode="valid"))
    tr = tc[WIN // 2: WIN // 2 + len(rho)]
    r4 = lambda a: np.round(np.asarray(a, float), 4).tolist()
    print(f"{label}: E = {E}, start ({z0[0]:+.4f}, {z0[1]:+.4f}), {len(s.t)} samples, {len(tc)} crossings, "
          f"running rho {rho.min():.3f} .. {rho.max():.3f}", flush=True)
    return dict(label=label, note=note, E=E, dt=DT, x=r4(s.y[0]), y=r4(s.y[1]), tc=r4(tc), sy=r4(C[:, 0]), spy=r4(C[:, 1]),
                tr=r4(tr), rho=r4(rho))


def background(E):
    """Context section at E: HH orbits classified in chirikov_sequence.pkl (every 3rd crossing)."""
    seq = pickle.loads((ROOT / "results" / "chirikov_sequence.pkl").read_bytes())
    d = min(seq, key=lambda x: abs(x["E"] - E))
    out = {"chaotic": [[], []], "locked": [[], []], "torus": [[], []]}
    for o in d["orbits"]:
        k = "torus" if o["kind"] == "other" else o["kind"]
        out[k][0] += np.round(o["y"][::3], 3).tolist(); out[k][1] += np.round(o["py"][::3], 3).tolist()
    return out


def theory(E):
    """Separatrices of the three chains from torus mapping (resonance_overlap_curves.pkl), if computed."""
    f = ROOT / "results" / "resonance_overlap_curves.pkl"
    if not f.exists():
        return {}
    D = pickle.loads(f.read_bytes())
    return {name: {k: np.round(D[(E, name)][k], 4).tolist() for k in ("outer", "inner")}
            for name in ("1/5", "2/13", "1/8") if (E, name) in D}


def zero_velocity_curve(E, n=360):
    """The curve Phi_HH(x, y) = E (edge of the region the orbits can reach), found along rays from the origin."""
    from scipy.optimize import brentq
    pts = []
    for th in np.linspace(0, 2 * np.pi, n, endpoint=False):
        c, s_ = np.cos(th), np.sin(th)
        r = brentq(lambda r: phi_hh(r * c, r * s_) - E, 0.0, 1.0)      # saddles at r = 1: Phi >= 1/6 > E there
        pts.append((round(r * c, 4), round(r * s_, 4)))
    return pts


def main():
    seq = pickle.loads((ROOT / "results" / "chirikov_sequence.pkl").read_bytes())
    d = min(seq, key=lambda x: abs(x["E"] - 0.115))
    between = [o for o in d["orbits"] if o["kind"] == "torus" and 0.14 < o["rho"] < 0.18]
    tor = between[len(between) // 2]
    orbits = [
        orbit("Regular torus between the chains", 0.115, (tor["y0"], 0.0), 3000.0,
              "A surviving torus between the 1/5 and 1/8 chains: it circles the loop orbit with an irrational rotation "
              "number and its crossings trace one closed curve."),
        orbit("Trapped in the 1/5 chain", 0.115, trapped_start(0.115, "1-5", 5), 3000.0,
              "Inside the 1/5 islands: the crossings ring the 5 islands in turn, and the orbit is a rosette that closes "
              "after 5 crossings, slightly thickened."),
        orbit("Trapped in the 1/8 chain", 0.115, trapped_start(0.115, "1-8", 8, frac=0.12), 3000.0,
              "Inside the 1/8 islands: the same, with 8 islands and an 8-fold rosette."),
        orbit("Chaotic, between the chains", 0.125, (-0.0845, 0.0), 40000.0,
              "Above the breakup: the tori that separated the chains are gone. The orbit sticks near the 1/5 chain, near "
              "the thin chains between, near the 1/8 chain, and wanders into the outer chaotic sea in between."),
    ]
    data = dict(orbits=orbits, background={str(E): background(E) for E in (0.115, 0.125)},
                theory={str(E): theory(E) for E in (0.115, 0.125)},
                boundary={str(E): np.round(np.c_[np.linspace(-0.6, 0.9, 300), np.sqrt(np.maximum(2 * (E - phi_hh(
                    0 * np.linspace(-0.6, 0.9, 300), np.linspace(-0.6, 0.9, 300))), 0))], 4).tolist() for E in (0.115, 0.125)})
    data["zvc"] = {str(E): zero_velocity_curve(E) for E in (0.115, 0.125)}
    out = ROOT / "r_updates" / "animation"
    out.mkdir(parents=True, exist_ok=True)
    (out / "data.js").write_text("const DATA = " + json.dumps(data, separators=(",", ":")) + ";\n")
    print(f"wrote {out / 'data.js'} ({(out / 'data.js').stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()

"""Repair member tori whose lattice-basis continuation jumped (seen at E = 0.125, u < 0: J1 < 0).

The member line is mirror symmetric: the torus at -u is the torus at +u with
    J' = (J1, J1 - J2),  theta' = (theta1 + theta2, -theta2),  I' = -I,
so
    Omega'  = (Omega1 + Omega2, -Omega2)
    OmegaI' = (-OmegaI1 - OmegaI2, OmegaI2)                  (OmegaI = dI/dJ)
    h'_{k1,k2} = (-1)^k1 h_{k1, k1 - k2}                     (the sign: angle origin moves by pi in theta1)
A node at u < 0 is replaced by the mirror of its +u partner when its J1 differs from the partner's.

Usage: python scripts/fix_mirror_rows.py --check   (rebuild every u < 0 node of the clean energies, report the error)
       python scripts/fix_mirror_rows.py --scan    (mirror error of every row in every *rows*.pkl, no changes)
       python scripts/fix_mirror_rows.py [files]   (repair; default results/structural_rows.pkl and
                                                    structural_rows_k7.pkl; keeps *.bak copies)
Found corrupt so far (2026-12-03/04): structural_rows*.pkl at E = 0.125 (21 nodes); dense_rows.pkl at E = 0.13,
0.135, 0.15 (all u < 0, u = -0.97..-0.68).
"""
import pickle
import shutil
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def mirror_h(h):
    K1, K2 = h.shape[0] // 2, h.shape[1] // 2
    out = np.zeros_like(h)
    for k1 in range(-K1, K1 + 1):
        for k2 in range(-K2, K2 + 1):
            k2m = k1 - k2
            if abs(k2m) <= K2:
                out[k1 + K1, k2 + K2] = (-1) ** (k1 % 2) * h[k1 + K1, k2m + K2]
    return out


def mirror(t, u):
    J, Om, OmI = np.asarray(t["J"]), np.asarray(t["Om"]), np.asarray(t["OmI"])
    m = dict(t, u=u, I=-t["I"], J=np.array([J[0], J[0] - J[1]]), Om=np.array([Om[0] + Om[1], -Om[1]]),
             OmI=np.array([-OmI[0] - OmI[1], OmI[1]]), h=mirror_h(t["h"]))
    if "h7" in t:
        m["h7"] = mirror_h(t["h7"])
    return m


def check():
    rows = pickle.loads((ROOT / "results" / "structural_rows_k7.pkl").read_bytes())
    for r in rows:
        if r["rows"] is None or abs(r["E"] - 0.125) < 1e-4:
            continue
        T = r["rows"]; us = np.array([t["u"] for t in T])
        err = {}
        for t in T:
            if t["u"] >= 0:
                continue
            p = T[int(np.argmin(np.abs(us + t["u"])))]
            m = mirror(p, t["u"])
            for k in ("J", "Om", "OmI", "h", "h7"):
                err[k] = max(err.get(k, 0.0), float(np.abs(np.asarray(m[k]) - np.asarray(t[k])).max()))
            err["I"] = max(err.get("I", 0.0), abs(m["I"] - t["I"]))
        print(f"E={r['E']:.4f} E_T={r['E_T']:.5f}: " + "  ".join(f"{k} {v:.1e}" for k, v in err.items()))


def label(r):
    return f"E={r['E']:.4f}" if "E" in r else f"key={r.get('key')}"


def scan():
    for f in sorted((ROOT / "results").glob("*rows*.pkl")):
        rows = pickle.loads(f.read_bytes())
        if not isinstance(rows, list) or not rows or "rows" not in rows[0]:
            continue
        worst, nbad = 0.0, 0
        for r in rows:
            T = r["rows"]
            if T is None:
                continue
            us = np.array([t["u"] for t in T])
            for t in T:
                if t["u"] >= 0:
                    continue
                p = T[int(np.argmin(np.abs(us + t["u"])))]
                if abs(p["u"] + t["u"]) > 1e-9:
                    continue
                e = float(np.abs(mirror(p, t["u"])["J"] - np.asarray(t["J"])).max() / np.abs(p["J"]).max())
                worst = max(worst, e); nbad += e > 1e-6
        print(f"{f.name:40s} worst mirror error in J {worst:.1e}; nodes off (>1e-6): {nbad}")


def repair(name):
    f = ROOT / "results" / name
    rows = pickle.loads(f.read_bytes())
    n = 0
    for r in rows:
        if r["rows"] is None:
            continue
        T = r["rows"]; us = np.array([t["u"] for t in T])
        for i, t in enumerate(T):
            if t["u"] >= 0:
                continue
            p = T[int(np.argmin(np.abs(us + t["u"])))]
            if abs(p["u"] + t["u"]) > 1e-9:
                continue
            if abs(t["J"][0] - p["J"][0]) > 1e-6 * abs(p["J"][0]):
                T[i] = mirror(p, t["u"]); n += 1
                print(f"  {name}: {label(r)} E_T={r['E_T']:.5f} u={t['u']:+.3f} repaired "
                      f"(J1 {t['J'][0]:+.4f} -> {p['J'][0]:+.4f})")
    if n:
        shutil.copy(f, f.with_suffix(".pkl.bak"))
        f.write_bytes(pickle.dumps(rows))
    print(f"{name}: {n} nodes repaired")


if __name__ == "__main__":
    files = [a for a in sys.argv[1:] if not a.startswith("-")]
    if "--check" in sys.argv:
        check()
    elif "--scan" in sys.argv:
        scan()
    else:
        for f in files or ["structural_rows_k7.pkl", "structural_rows.pkl"]:
            repair(f)

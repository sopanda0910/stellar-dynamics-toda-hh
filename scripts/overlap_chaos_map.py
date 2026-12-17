"""Where perturbation theory about Toda puts HH's chaos, pixel by pixel, against HH's own chaos map.

Theory (no HH orbit input): the resonant reference H_ref = H_bar(J) + 2A(J) cos 3 theta_2 (second order about the fitted
Toda member, k1 <= 7) and the island chains found by perturbation theory about it (results/second_order_layer_k7_E<E>.pkl):
each chain's resonant torus, at enclosed area A from its own centre (loop orbit or stable triple orbit), and its island
half-width dA. Chirikov's 2/3 rule applied from the separatrix inward (chaotic_layer.layer_edge, primary harmonics) gives the
zone where the chains overlap: on each side, from the predicted layer edge out to H_ref's separatrix.

Each pixel of HH's SALI chaos map (results/chaosmap_hh_E<E>_n120_T3000.npz) is a point z of the section x = 0, p_x > 0 at HH
energy E. In member units it lies on a Toda torus with actions J and angles theta (todahh.toda_aa.TodaAA.aa). Its H_ref value
h = H_bar(J) + 2A(J) cos 3 theta_2 and its J1 fix the H_ref torus through it (ResonantReference.action), hence its side and
enclosed area. The pixel is then
    predicted chaotic   if that area lies in its side's overlap zone,
    in a chain's band   if it lies within dA of an isolated chain's resonant torus (the band that contains its islands),
    regular torus       otherwise.
This identifies Toda's (theta, J) with HH's phase-space coordinates (no generator), the same approximation as the H_ref
curves of separatrix_three_ways.py. Pixels near y = 0 lie on member tori above the stored grid; the rows of
extend_rows.py (E = 0.105) cover them. Pixels still outside the grid (next to the loop orbits, |u| > 0.97) are shown as
regular: they are deep inside the loop-orbit islands.

Writes figures/07_resonant_reference_and_layer/overlap_chaos_map.png and results/overlap_chaos_map_E<E>.{pkl,txt}.
Usage: .venv/Scripts/python scripts/overlap_chaos_map.py [E] [--recompute]     (default E = 0.105; ~2 min on 8 cores)
"""
import pickle
import sys
from multiprocessing import Pool
from pathlib import Path

if "--k7" not in sys.argv:
    sys.argv.append("--k7")
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "scripts"))
from resonances import load_rows_file  # noqa: E402
from structural_toda import params  # noqa: E402
from chaotic_layer import layer_edge  # noqa: E402
from second_order_layer import primaries  # noqa: E402

E = float(next((x for x in sys.argv[1:] if x[0].isdigit()), 0.105))
_REF = None


def low_priority():
    """Run this process below normal priority (Windows: worker processes do not inherit it from the parent)."""
    try:
        import ctypes
        ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x4000)   # BELOW_NORMAL
    except Exception:
        import os
        try:
            os.nice(10)
        except Exception:
            pass


def setup():
    """H_ref at energy E (member units) and the member scaling."""
    global _REF
    low_priority()
    from resonant_reference import ResonantReference
    a, kap, _ = params(E)
    rs = [o for o in load_rows_file("structural_rows.pkl") if abs(o["E"] - E) < 1e-4 and o["rows"]]
    ext = ROOT / "results" / f"structural_rows_k7_ext_E{E:.4f}.pkl"      # rows above the stored grid (extend_rows.py)
    if ext.exists():
        rs += [o for o in pickle.loads(ext.read_bytes()) if o["rows"]]
    _REF = (ResonantReference(sorted(rs, key=lambda r: r["E_T"]), E / kap), a, kap)


def classify_pixel(args):
    """(side, enclosed area in HH units) of the H_ref torus through the section point (y, p_y) at HH energy E;
    ('none', nan) where the point's Toda torus is outside H_ref's grid.

    The point's Toda torus is labelled by its Toda energy and Henon integral, both closed-form functions of the point. It is
    built from the lattice implied by the grid's stored frequencies at that (E_T, u), then polished (torus_shape.torus_at):
    ~0.1 s, against ~2 s for a lattice search from scratch, with the same result to 1e-12. The point's angles come from
    Newton's method on that torus; its actions J are the torus's."""
    from torus_shape import torus_at
    from todahh.toda_aa import i_max
    from todahh.potentials import phi_hh, phi_toda, henon_integral
    if _REF is None:
        setup()
    ref, a, kap = _REF
    g = ref.g
    y, py = args
    px2 = 2 * (E - phi_hh(0.0, y)) - py * py
    if px2 <= 0:
        return "none", np.nan
    Z = np.array([0.0, a * y, np.sqrt(px2) / np.sqrt(kap), py / np.sqrt(kap)])     # HH -> member units
    ET = 0.5 * (Z[2] ** 2 + Z[3] ** 2) + phi_toda(Z[0], Z[1])                       # Toda energy of the point
    u = float(henon_integral(Z)) / i_max(ET)                                        # its place in the torus family
    if not (g.ET[0] <= ET <= g.ET[-1]) or abs(u) > 0.97:
        return "none", np.nan
    try:
        T = torus_at(ET, u, [float(g.v("Om1", ET, u)), float(g.v("Om2", ET, u))],
                     [float(g.v("OmI1", ET, u)), float(g.v("OmI2", ET, u))])
        th, J = T.angles_of(Z, guess=(0.0, 0.0)), T.J
    except Exception:
        return "none", np.nan
    h = float(g.v("Hbar", ET, abs(u))) + 2 * float(g.v("A", ET, abs(u))) * np.cos(3 * th[1])   # H_ref at the point
    res = ref.action(J[0], h)
    if res is None:
        return "none", np.nan
    kind, Jt, _ = res
    area = 2 * np.pi * Jt if kind == "lib" else 2 * np.pi * (J[0] - Jt)
    return kind, area * np.sqrt(kap) / a


def zones():
    """Per side: H_ref separatrix area, the 2/3-rule layer edge, the chains (A, dA, label) and which of them are in the
    overlapping cluster that reaches the separatrix."""
    L = pickle.loads((ROOT / "results" / f"second_order_layer_k7_E{E:.4f}.pkl").read_bytes())
    out = {}
    for kind in ("circ", "lib"):
        R = L[kind]
        prim = [c for c in primaries(R["ch"], "dA") if c["mn"][0] == 1]
        edge, bound = layer_edge(prim, R["A_sx"], 2 / 3)
        chains = [dict(A=c["A"], dA=c["dA"], lab=f"{c['p']}/{c['q']}", inzone=c["A"] + c["dA"] > edge) for c in prim]
        out[kind] = dict(A_sx=R["A_sx"], edge=edge, chains=chains)
    return out


def classes(C, Zn, shape):
    """Theory class per pixel: 0 outside the energy surface, 1 regular torus, 2 in an isolated chain's band,
    3 predicted chaotic (in the overlap zone)."""
    T = np.zeros(shape, int)
    for (i, j), (kind, A) in zip(C["idx"], C["res"]):
        if kind not in ("circ", "lib"):
            T[i, j] = 1
            continue
        z = Zn[kind]
        if A >= z["edge"]:
            T[i, j] = 3
        elif any(abs(A - c["A"]) <= c["dA"] for c in z["chains"] if not c["inzone"]):
            T[i, j] = 2
        else:
            T[i, j] = 1
    return T


def theory_map(E_):
    """(Y, P_Y, mask, theory classes) at HH energy E_ from the cached pixel classification, or None if not computed."""
    global E
    E = E_
    f = ROOT / "results" / f"overlap_chaos_map_E{E:.4f}.pkl"
    if not f.exists():
        return None
    cm = np.load(ROOT / "results" / f"chaosmap_hh_E{E:.5f}_n120_T3000.npz")
    return cm["Y"], cm["PY"], cm["mask"].astype(bool), classes(pickle.loads(f.read_bytes()), zones(), cm["Y"].shape)


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from todahh import plotstyle as ps
    cm = np.load(ROOT / "results" / f"chaosmap_hh_E{E:.5f}_n120_T3000.npz")
    Y, PY, mask, chaotic = cm["Y"], cm["PY"], cm["mask"], cm["chaotic"]
    Zn = zones()
    cache = ROOT / "results" / f"overlap_chaos_map_E{E:.4f}.pkl"
    if cache.exists() and "--recompute" not in sys.argv:
        C = pickle.loads(cache.read_bytes())
    else:
        # The section is symmetric under p_y -> -p_y (time reversal with x -> -x), and so is the classification: compute
        # the half with p_y >= 0 and copy it to the mirror pixels (rows of the map are p_y, symmetric about 0).
        idx = np.argwhere(mask)
        half = [(i, j) for i, j in idx if PY[i, j] >= 0]
        with Pool(int(__import__("os").environ.get("NPROC", 8)), initializer=setup) as pool:   # NPROC workers (default 8)
            res_h = pool.map(classify_pixel, [(Y[i, j], PY[i, j]) for i, j in half], chunksize=8)
        got = dict(zip(half, res_h))
        nr = Y.shape[0]
        res = [got.get((i, j), got.get((nr - 1 - i, j), ("none", np.nan))) for i, j in idx]
        C = dict(idx=idx, res=res)
        cache.write_bytes(pickle.dumps(C))
    T = classes(C, Zn, Y.shape)
    m = mask.astype(bool)
    hc = chaotic.astype(bool) & m
    tc = (T == 3) & m
    agree = np.mean(hc[m] == tc[m])
    caught = (hc & tc).sum() / max(hc.sum(), 1)
    precise = (hc & tc).sum() / max(tc.sum(), 1)
    lines = [f"HH energy E = {E}: theory (H_ref, 2nd order, 2/3 rule) against HH's SALI chaos map, {m.sum()} pixels",
             f"  pixels classified the same (chaotic / not): {agree:.3f}",
             f"  HH-chaotic pixels inside the predicted overlap zone: {caught:.3f}",
             f"  predicted-overlap pixels that HH finds chaotic: {precise:.3f}",
             f"  loop side: layer edge {Zn['circ']['edge']:.4f}, separatrix {Zn['circ']['A_sx']:.4f};  "
             f"island side: layer edge {Zn['lib']['edge']:.4f}, separatrix {Zn['lib']['A_sx']:.4f} (areas, HH units)"]
    (ROOT / "results" / f"overlap_chaos_map_E{E:.4f}.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))

    # ---- figure
    ps.use()
    from matplotlib.colors import ListedColormap
    fig = plt.figure(figsize=(16, 11.5), layout="constrained")
    g = fig.add_gridspec(2, 2, height_ratios=[1.35, 1])
    ext = [Y.min(), Y.max(), PY.min(), PY.max()]       # arrays are indexed [p_y, y]: rows = p_y, so no transpose
    a = fig.add_subplot(g[0, 0])
    cmap = ListedColormap(["white", "#d9dde8", "#5aa2ff", "#d6303a"])
    a.imshow(np.where(m, T, 0), origin="lower", extent=ext, cmap=cmap, vmin=0, vmax=3, interpolation="nearest",
             aspect="auto")
    a.set(xlabel=ps.SECTION_Y, ylabel=ps.SECTION_PY,
          title="(a) Theory: H_ref and the chains about it (2nd-order PT about Toda)")
    for col, lab in (("#d9dde8", "regular torus"), ("#5aa2ff", "island band of an isolated chain"),
                     ("#d6303a", "chains overlap (2/3 rule): predicted chaotic")):
        a.plot([], [], "s", color=col, ms=10, label=lab)
    a.legend(fontsize=9, loc="lower left")
    b = fig.add_subplot(g[0, 1], sharex=a, sharey=a)
    H = np.where(m, np.where(hc, 3, 1), 0)
    b.imshow(H, origin="lower", extent=ext, cmap=ListedColormap(["white", "#d9dde8", "#d9dde8", "black"]), vmin=0,
             vmax=3, interpolation="nearest", aspect="auto")
    b.contour(Y, PY, np.where(m, (T == 3).astype(float), np.nan), levels=[0.5], colors="#d6303a", linewidths=1.6)
    b.plot([], [], "s", color="black", ms=10, label="HH chaotic (SALI < 1e-8 by t = 3000)")
    b.plot([], [], "s", color="#d9dde8", ms=10, label="HH regular")
    b.plot([], [], "-", color="#d6303a", lw=1.6, label="edge of the predicted chaotic zone, from (a)")
    b.set(xlabel=ps.SECTION_Y, title=f"(b) HH, numerical orbits: {agree:.0%} of pixels classified alike")
    b.legend(fontsize=9, loc="lower left")
    # (c) the chains as intervals in enclosed area, each side
    L = pickle.loads((ROOT / "results" / f"second_order_layer_k7_E{E:.4f}.pkl").read_bytes())
    Hh = np.load(ROOT / "results" / f"hh_rho_area_E{E:.4f}.npz")["rows"]
    for k, (kind, code, lab) in enumerate((("circ", 0, "loop side: area enclosed about the loop orbit"),
                                           ("lib", 1, "island side: area enclosed about the stable triple orbit"))):
        c_ = fig.add_subplot(g[1, k])
        z = Zn[kind]
        ch = sorted(z["chains"], key=lambda c: c["A"])
        for n, c in enumerate(ch):
            col = "#d6303a" if c["inzone"] else "#5aa2ff"
            c_.barh(n, 2 * c["dA"], left=c["A"] - c["dA"], height=0.7, color=col, alpha=0.8)
            if c["dA"] > 0.0012 or n % 3 == 0:
                c_.text(c["A"] + c["dA"] + 0.001, n, c["lab"], va="center", fontsize=8)
        c_.axvspan(z["edge"], z["A_sx"], color="#d6303a", alpha=0.1, lw=0)
        c_.axvline(z["edge"], color="#d6303a", ls="--", lw=1.2, label=f"predicted layer edge {z['edge']:.4f}")
        c_.axvline(z["A_sx"], color="k", lw=1.2, label=f"H_ref separatrix {z['A_sx']:.4f}")
        hh = Hh[Hh[:, 0] == code]
        from chaotic_layer import hh_edge
        e_hh, _, free = hh_edge(hh, 2 * z["A_sx"] if kind == "lib" else 1.5 * z["A_sx"])
        c_.axvline(e_hh, color="k", ls=":", lw=1.6, label=f"HH's last regular torus {e_hh:.4f}")
        c_.set(xlabel=lab + " (HH units)", yticks=[], ylim=(-1, len(ch)),
               xlim=(0, z["A_sx"] * 1.04),
               title=f"({'cd'[k]}) Every chain as the band of area its islands occupy (blue: isolated; red: overlapping)")
        c_.legend(fontsize=8.5, loc="upper left")
    fig.suptitle(f"Is HH chaotic exactly where the resonances of perturbation theory about Toda overlap? HH energy E = {E}; "
                 "section x = 0, p_x > 0", fontsize=12.5)
    fig.savefig(ps.figpath(f"overlap_chaos_map__E{E:.3f}.png"))     # one file per energy


if __name__ == "__main__":
    main()

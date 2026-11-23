"""Grid driver: launch a lattice of initial conditions on the section
x = 0, p_x > 0 at fixed energy and classify each as regular or chaotic."""
import numpy as np

from .potentials import POTENTIALS
from . import fastint

from .fastint import SALI_CHAOS  # noqa: E402  (SALI below this by t_end => chaotic)


def section_bounds(E, pot):
    """y range and |p_y| max of the allowed region on x = 0."""
    phi, _ = POTENTIALS[pot]
    ys = np.linspace(-1.5, 1.5, 30001)
    allowed = phi(0.0, ys) < E
    # keep only the connected interval containing y = 0 (HH's potential
    # turns over beyond the saddle at y = 1, giving a second, unbound interval)
    i0 = np.argmin(np.abs(ys))
    lo = i0
    while lo > 0 and allowed[lo - 1]:
        lo -= 1
    hi = i0
    while hi < len(ys) - 1 and allowed[hi + 1]:
        hi += 1
    seg = ys[lo:hi + 1]
    pymax = np.sqrt(2.0 * (E - phi(0.0, seg))).max()
    return seg[0], seg[-1], pymax


def section_grid(E, pot="hh", n=100, pad=0.01):
    """Return (Y, PY, mask, w0): a uniform n x n grid over the allowed region
    and phase-space starts w0 (M, 4) for the points inside it (mask True)."""
    phi, _ = POTENTIALS[pot]
    y0, y1, pym = section_bounds(E, pot)
    ys = np.linspace(y0 - pad, y1 + pad, n)
    pys = np.linspace(-pym - pad, pym + pad, n)
    Y, PY = np.meshgrid(ys, pys)
    ke = 2.0 * (E - phi(0.0, Y)) - PY**2
    mask = (ke > 1e-10) & (Y >= y0) & (Y <= y1)
    px = np.sqrt(np.where(mask, ke, 0.0))
    w0 = np.stack([np.zeros(mask.sum()), Y[mask], px[mask], PY[mask]], axis=1)
    return Y, PY, mask, w0


def chaos_map(E, pot="hh", n=100, t_end=1000.0, dt=0.02, chunk=4000):
    """Classify an n x n section grid. Returns dict with grids (NaN outside
    the allowed region) of log10 SALI_min, mLCE, a boolean chaotic grid,
    and the regular area fraction (fraction of allowed (y, p_y) area)."""
    Y, PY, mask, w0 = section_grid(E, pot, n)
    sali = np.empty(len(w0)); mlce = np.empty(len(w0)); dE = np.empty(len(w0))
    tch = np.empty(len(w0))
    for i in range(0, len(w0), chunk):
        r = fastint.run(w0[i:i + chunk], t_end, pot=pot, dt=dt)
        sali[i:i + chunk] = r["sali_min"]
        mlce[i:i + chunk] = r["mlce"]
        dE[i:i + chunk] = r["dE"]
        tch[i:i + chunk] = r["t_chaos"]

    def to_grid(v, fill=np.nan):
        g = np.full(Y.shape, fill, dtype=float)
        g[mask] = v
        return g

    chaotic = sali < SALI_CHAOS
    return {
        "E": E, "pot": pot, "Y": Y, "PY": PY, "mask": mask,
        "log_sali": to_grid(np.log10(np.maximum(sali, 1e-16))),
        "mlce": to_grid(mlce),
        "chaotic": to_grid(chaotic.astype(float)),
        "t_chaos": to_grid(tch),  # inf = never flagged within t_end
        "regular_fraction": 1.0 - chaotic.mean(),
        "max_dE": dE.max(),
        "t_end": t_end,
    }


def chaos_map_cached(E, pot="hh", n=120, t_end=3000.0, cache_dir=None, **kw):
    """chaos_map, cached as results/chaosmap_<pot>_E<E>_n<n>_T<T>.npz."""
    from pathlib import Path
    cache_dir = Path(cache_dir or Path(__file__).resolve().parents[1] / "results")
    cache_dir.mkdir(exist_ok=True)
    f = cache_dir / f"chaosmap_{pot}_E{E:.5f}_n{n}_T{t_end:g}.npz"
    if f.exists():
        d = dict(np.load(f))
        for k in ("E", "regular_fraction", "max_dE", "t_end"):
            d[k] = float(d[k])
        d["pot"] = str(d["pot"])
        return d
    r = chaos_map(E, pot, n, t_end, **kw)
    np.savez_compressed(f, **r)
    return r

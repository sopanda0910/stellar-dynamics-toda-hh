"""Helpers shared by the Poisson-count and stickiness analyses: loading the
long-orbit data, binning crossings onto the chaos-map pixel grid, and
geometry of the chaotic sea (islands, distance to the nearest island)."""
from pathlib import Path

import numpy as np
from scipy import ndimage

from .grid import chaos_map_cached

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"


def load(E, n_map=120, t_map=3000.0):
    """Return (orbits, cmap) for energy E. orbits is a dict with arrays
    i, t, y, py (one entry per section crossing, sorted by orbit then time)."""
    d = dict(np.load(RES / f"longorbits_hh_E{E:.5f}.npz"))
    m = chaos_map_cached(E, "hh", n=n_map, t_end=t_map)
    return d, m


class SeaGeometry:
    """Pixel geometry of one energy's section.

    comp      main chaotic component (bool grid)
    obstacle  allowed pixels not in comp: islands (+ any detached chaotic layers)
    islands   integer labels of 8-connected obstacle components (0 = none)
    dist      distance (in pixels) from each pixel to the nearest obstacle pixel
    near      label of that nearest island
    """

    def __init__(self, cmap, comp):
        self.Y, self.PY = cmap["Y"], cmap["PY"]
        self.mask = cmap["mask"].astype(bool)
        self.comp = comp.astype(bool)
        self.obstacle = self.mask & ~self.comp
        self.islands, self.n_islands = ndimage.label(self.obstacle, structure=np.ones((3, 3)))
        if self.obstacle.any():
            self.dist, inds = ndimage.distance_transform_edt(~self.obstacle, return_indices=True)
            self.near = self.islands[inds[0], inds[1]]
        else:
            self.dist = np.full(self.mask.shape, np.inf)
            self.near = np.zeros(self.mask.shape, dtype=int)
        self.y0, self.dy = self.Y[0, 0], self.Y[0, 1] - self.Y[0, 0]
        self.p0, self.dp = self.PY[0, 0], self.PY[1, 0] - self.PY[0, 0]
        self.shape = self.mask.shape

    def pixel(self, y, py):
        """(row, col) pixel index of section points (clipped to grid)."""
        j = np.clip(np.rint((y - self.y0) / self.dy).astype(int), 0, self.shape[1] - 1)
        i = np.clip(np.rint((py - self.p0) / self.dp).astype(int), 0, self.shape[0] - 1)
        return i, j

    def island_sizes(self):
        return ndimage.sum(self.obstacle, self.islands, index=np.arange(1, self.n_islands + 1))

    def island_centres(self):
        """Deepest pixel of each island (max distance to the sea) as (y, py)."""
        inner = ndimage.distance_transform_edt(self.obstacle)
        out = []
        for k in range(1, self.n_islands + 1):
            sel = self.islands == k
            flat = np.where(sel, inner, -1).argmax()
            i, j = np.unravel_index(flat, self.shape)
            out.append((self.Y[i, j], self.PY[i, j], inner[i, j]))
        return np.array(out)


def block_counts(i, j, shape, b):
    """Counts of points on b x b pixel blocks."""
    H = np.zeros((shape[0] // b + 1, shape[1] // b + 1))
    np.add.at(H, (i // b, j // b), 1)
    return H


def block_sum(grid, b):
    """Sum a pixel grid over b x b blocks (same block layout as block_counts)."""
    s0, s1 = grid.shape[0] // b + 1, grid.shape[1] // b + 1
    pad = np.zeros((s0 * b, s1 * b))
    pad[:grid.shape[0], :grid.shape[1]] = grid
    return pad.reshape(s0, b, s1, b).sum(axis=(1, 3))

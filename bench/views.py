"""Geometry and deterministic case selection for the visual comparisons."""
from dataclasses import dataclass

import numpy as np
from scipy.ndimage import map_coordinates, uniform_filter1d

from twoslices import xyz_grid


@dataclass
class Case:
    cube: str
    row: dict

    @property
    def key(self):
        return self.cube, self.row["label"]

    @property
    def slug(self):
        return f"{self.cube}_{self.row['label']}"

    def difference(self, field, other, grid="full"):
        a, b = [self.row[grid][k] for k in ("two_slices", other)]
        divisor = "visible" if grid == "full" else "total"
        return a[field] / a[divisor] - b[field] / b[divisor]


def choose(data):
    """Use the full-grid rate change. Break ties by cube name then label."""
    ordered = [Case(b["cube"], row) for b in data for row in b["strips"]
               if row["full"]["two_slices"]["visible"]]

    def gain(k):
        return -k.difference("wrong", "independent"), k.key

    if not ordered:
        raise ValueError("Need at least one strip with reference support")
    ordered.sort(key=gain)
    results = {"largest-decrease": ordered[-1], "middle": ordered[(len(ordered)-1) // 2],
               "largest-increase": ordered[0]}
    paired = [item for item in ordered if "paired" in item.row]
    if paired:
        results["external-shortfall"] = min(
            paired, key=lambda k: (k.difference("hit_all", "rectobridge_trace", "paired"), k.key))
    return results


def grids(predictions, row):
    """Sample all methods on the common two-voxel index grid."""
    start, depth = row["start"], row["axis"]
    result = {}
    for key in ("independent", "rectobridge_trace", "two_slices"):
        if key in predictions:
            grid = predictions[key]
            if grid.ndim == 2:
                grid = xyz_grid(grid, start, depth, (32, 0, 0))[2:-1:2, ::2]
            result[key] = grid
    if len({a.shape for a in result.values()}) != 1:
        raise ValueError("The methods cover different index sets")
    return result


def classes(xyz, labels, target):
    """0 outside, 1 unlabeled, 2 other positive ID, 3 requested ID."""
    positions = np.rint(xyz[..., ::-1]).astype(np.int64)
    inside = ((positions >= 0) & (positions < labels.shape)).all(axis=2)
    out = np.zeros(inside.shape, dtype=np.uint8)
    ref = labels[tuple(positions[inside].T)]
    out[inside] = 1 + (ref > 0).astype(np.uint8) + (ref == target)
    return out


def section(maps):
    """Find the strongest smoothed change in hit and wrong rates, in either direction."""
    def quality(c):
        return (c == 3).mean(axis=1) - (c == 2).mean(axis=1)
    change = quality(maps["two_slices"]) - quality(maps["independent"])
    contrast = np.abs(uniform_filter1d(change, 5))
    middle = len(change) // 2
    index = int(np.argmax(contrast[2:-2])) + 2 if contrast.max() > 1e-8 else middle
    return 34 + 2 * index


def densify(xyz):
    """Bilinear subdivision for display only. Scores use the original vertices."""
    h, w = xyz.shape[:2]
    r, c = np.mgrid[:2 * h - 1, :2 * w - 1] / 2
    return np.stack([map_coordinates(p, (r, c), order=1)
                     for p in np.moveaxis(xyz, -1, 0)], axis=-1)


def intersect(xyz, z):
    """Intersect both triangles of each quad with a fixed XY section.

    The half-open convention keeps an edge lying on a section only on one
    side. It also handles meshes whose Z varies across a single row.
    """
    a, b, c, d = [x.reshape(-1, 3) for x in
                  (xyz[:-1, :-1], xyz[1:, :-1], xyz[1:, 1:], xyz[:-1, 1:])]
    tri = np.concatenate((np.stack((a, b, c), axis=1), np.stack((a, c, d), axis=1)))
    below = tri[:, :, 2] < z
    keep = below.any(axis=1) & ~below.all(axis=1)
    tri, below = tri[keep], below[keep]
    i, j = np.nonzero(below != np.roll(below, -1, axis=1))
    p, q = tri[i, j], tri[i, (j + 1) % 3]
    alpha = ((z - p[:, 2]) / (q[:, 2] - p[:, 2]))[:, None]
    points = p[:, :2] + alpha * (q[:, :2] - p[:, :2])
    edges = points.reshape(-1, 2, 2)
    return edges[np.linalg.norm(edges[:, 0] - edges[:, 1], axis=1) > 1e-6]

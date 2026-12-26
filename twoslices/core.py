"""Bridge a gap between traced cross-sections of a papyrus sheet."""
from dataclasses import dataclass

import numpy as np
from scipy.ndimage import gaussian_filter, gaussian_filter1d, map_coordinates, uniform_filter

from ._paths import paths
from ._shape import fit
from .geometry import Anchors, Surface, STEEP_LIMIT
from .order import constrained


def _sample_indices(n):
    return np.unique(np.r_[np.arange(0, n, 2), n - 1]).astype(np.int32)


def _box(values):
    for _ in range(2):
        uniform_filter(values, (3, 5, 5), output=values)
    return values


@dataclass
class _Fields:
    signal: np.ndarray
    cost: np.ndarray
    axial: np.ndarray
    cross: np.ndarray
    z: np.ndarray
    angular: tuple[np.ndarray, np.ndarray] | None = None


def _features(ct, *, need_angular=False):
    if ct.ndim != 3 or min(ct.shape) < 2 or ct.dtype.kind not in "iuf":
        raise ValueError("Expected an intensity array (section, column, depth)")
    if ct.shape[0] < 3:
        raise ValueError("Leave at least one section between the inputs")
    x = np.array(ct, dtype=np.float32, order="C", copy=True)
    if not np.isfinite(x).all():
        raise ValueError("CT values must be finite")
    lo, hi = np.percentile(x[::4, ::4, ::4], [1, 99])
    if hi <= lo:
        lo, hi = float(x.min()), float(x.max())
    if hi <= lo:
        raise ValueError("There is no intensity variation in this slab")
    x -= lo
    x /= hi - lo
    np.clip(x, 0, 1, out=x)

    # A small window of gradients gives a least-squares estimate of the
    # displacement that keeps intensity constant along each chart direction.
    z = _sample_indices(len(x))
    smoothed = gaussian_filter(x, 1.45)
    g = smoothed[z]
    gz = np.empty_like(g)
    for row, k in enumerate(z):
        low, high = max(0, k - 1), min(len(x) - 1, k + 1)
        gz[row] = (smoothed[high] - smoothed[low]) / (high - low)
    del smoothed
    gu, gd = np.gradient(g, axis=(1, 2))
    normal = _box(gd * gd)
    normal += max(float(normal.mean()) * 0.05, 1e-9)

    def slope(other):
        mixed = -_box(gd * other)
        ordinary = mixed / normal
        large = None
        if need_angular:
            # For oblique sheets estimate the principal axis in this 2D
            # tensor. The direction becomes unreliable near isotropic patches.
            energy = _box(other * other)
            diff = normal - energy
            theta = 0.5 * np.arctan2(2 * mixed, diff)
            angular = np.tan(theta).clip(-STEEP_LIMIT, STEEP_LIMIT)
            anisotropy = np.sqrt(diff**2 + 4 * mixed**2) / (normal + energy)
            weight = 0.94 * np.minimum(1, 1.4 * anisotropy)
            large = (ordinary + (angular - ordinary) * weight).clip(-STEEP_LIMIT, STEEP_LIMIT)
        return np.clip(ordinary, -1.8, 1.8, out=ordinary), large

    axial, steep_z = slope(gz)
    cross, steep_u = slope(gu)
    del gz, gu, gd, normal
    g -= 0.75 * gaussian_filter1d(g, 7, axis=-1)
    g *= -0.20
    return _Fields(x, g, axial, cross, z, (steep_z, steep_u) if need_angular else None)


def _restore(q, z, u):
    rows = np.interp(np.arange(z[-1] + 1), z, np.arange(len(z)))
    columns = np.interp(np.arange(u[-1] + 1), u, np.arange(len(u)))
    return map_coordinates(q, np.broadcast_arrays(rows[:, None], columns[None, :]),
                           order=1, mode="nearest")


def _recenter(signal, patch, a):
    """Sample a bent stack of intensity profiles around the proposed surface."""
    center = gaussian_filter(patch, 1.0)
    offsets = np.arange(-10, 11, dtype=np.float32)
    # Interpolate only in depth. The two other coordinates are integer positions.
    loc = np.clip(center[:, :, None] + offsets, 0, signal.shape[2] - 1)
    lower = loc.astype(np.int32)
    frac = loc - lower.astype(np.float32)
    z = np.arange(center.shape[0])[:, None, None]
    u = np.arange(center.shape[1])[None, :, None]
    lines = ((1 - frac) * signal[z, u, lower]
             + frac * signal[z, u, np.minimum(lower + 1, signal.shape[2] - 1)])
    response = gaussian_filter(lines, (1.4, 1.4, 1.6))
    response -= 0.013 * offsets**2
    response -= response.max(axis=-1, keepdims=True)
    weights = np.exp(36.0 * response)
    shift = (weights * offsets).sum(axis=2) / weights.sum(axis=2)
    q = center + gaussian_filter(shift, 0.7)
    np.clip(q, 0, signal.shape[2] - 1, out=q)
    q[0], q[-1] = a.front, a.back
    return q


def _trace(fields, a):
    u = _sample_indices(len(a.front))
    indices = a.start + u
    steep = a.steep(len(fields.signal))
    slopes = fields.angular if steep else (fields.axial, fields.cross)
    local = [np.take(block, indices, axis=1) for block in (fields.cost, *slopes)]
    raw, shared = paths(*local, fields.z, u, a.front[u], a.back[u], steep)
    del local
    signal = fields.signal[:, a.start:a.stop]
    direct = _restore(raw, fields.z, u)
    pooled = _restore(shared, fields.z, u)
    direct[0], direct[-1] = a.front, a.back
    pooled[0], pooled[-1] = a.front, a.back
    independent = _recenter(signal, direct, a)
    if steep:
        # Integrating large slopes as ordinary depth differences is unstable.
        return independent, independent, _recenter(signal, pooled, a)
    tilts = [s[:, a.start:a.stop] for s in slopes]
    smoothed = _recenter(signal, fit(direct, *tilts, fields.z), a)
    coupled = _recenter(signal, fit(pooled, *tilts, fields.z), a)
    return independent, smoothed, coupled


def bridge(ct, anchors, *, min_spacing=7.0):
    """Trace one or several sheets in the same chart.

    Supply a [z, u, d] intensity slab including both boundary slices. For
    depth X use the usual ZYX array. For depth Y transpose the last two axes.
    Each Anchors object covers an arbitrary interval of u. Different sheets
    must have consistent order wherever they overlap. No labels are used.
    """
    ct = np.asarray(ct)
    group = list(anchors)
    if ct.ndim != 3 or not group or not all(isinstance(a, Anchors) for a in group):
        raise ValueError("Supply a 3D CT slab and at least one pair of curves")
    if len({a.name for a in group}) != len(group):
        raise ValueError("Sheet names must be unique")
    for a in group:
        a.check(ct.shape)
    # Check endpoint compatibility before allocating volume-sized work buffers.
    constrained(group, [np.stack([a.front, a.back]) for a in group],
                ct.shape[-1], min_spacing)
    fields = _features(ct, need_angular=any(a.steep(len(ct)) for a in group))
    tracks = [_trace(fields, a) for a in group]
    del fields
    ordered = constrained(group, [t[2] for t in tracks], ct.shape[-1], min_spacing)
    control = constrained(group, [t[1] for t in tracks], ct.shape[-1], min_spacing)
    return [Surface(a, q, single, coupled, smooth,
                    np.maximum(np.abs(smooth - coupled), np.abs(coupled - q)))
            for a, (single, _, coupled), q, smooth in zip(group, tracks, ordered, control)]

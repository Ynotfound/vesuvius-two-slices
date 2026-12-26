"""Boundary geometry and chart conventions used by the tracer and the CLI."""

from dataclasses import dataclass
import operator

import numpy as np


STEEP_LIMIT = 8


@dataclass(frozen=True)
class Anchors:
    """One pair of depth curves in a section / transverse / depth chart.

    Both arrays have one entry per integer transverse coordinate. The first
    coordinate is start. Values are local voxel depths, including fractions.
    """
    name: str
    start: int
    front: np.ndarray
    back: np.ndarray

    def __post_init__(self):
        if not isinstance(self.name, str) or not self.name.strip():
            raise ValueError("Provide a nonempty name")
        start = operator.index(self.start)
        if start < 0:
            raise ValueError("Negative transverse coordinate")
        object.__setattr__(self, "start", start)
        for field in ("front", "back"):
            a = np.array(getattr(self, field), dtype=np.float32, copy=True)
            if a.ndim != 1 or len(a) < 2 or not np.isfinite(a).all():
                raise ValueError("Each boundary needs at least two finite depths")
            a.flags.writeable = False
            object.__setattr__(self, field, a)
        if self.front.shape != self.back.shape:
            raise ValueError("The two curves must span the same columns")

    @property
    def stop(self):
        return self.start + len(self.front)

    @classmethod
    def from_knots(cls, name, front, back):
        """Interpolate two sequences of (column, depth) knots on their shared extent."""
        curves = []
        for xy in (front, back):
            xy = np.asarray(xy, dtype=np.float64)
            if (xy.ndim != 2 or xy.shape[1] != 2 or len(xy) < 2
                    or not np.isfinite(xy).all()):
                raise ValueError("Provide at least two finite (column, depth) pairs")
            xy = xy[np.argsort(xy[:, 0])]
            if (np.diff(xy[:, 0]) <= 0).any():
                raise ValueError("A curve cannot give two depths at the same column")
            curves.append(xy)
        left = int(np.ceil(max(x[0, 0] for x in curves)))
        right = int(np.floor(min(x[-1, 0] for x in curves)))
        if left < 0 or right <= left or right - left >= 65536:
            raise ValueError("Check the overlap and local voxel coordinates of the curves")
        columns = np.arange(left, right + 1)
        return cls(name, left, *(np.interp(columns, x[:, 0], x[:, 1]) for x in curves))

    def steep(self, height):
        """Choose the metric from the input curves alone."""
        shift = np.abs(self.front - self.back)
        span = height - 1
        return bool(np.median(shift) >= 0.25 * span or shift.max() > 2 * span)

    def check(self, shape):
        height, width, depth = shape
        if self.stop > width:
            raise ValueError(f"{self.name} extends beyond the transverse axis")
        for a in (self.front, self.back):
            if a.min() < 0 or a.max() > depth - 1:
                raise ValueError(f"{self.name} leaves the depth range")
        limit = STEEP_LIMIT if self.steep(height) else 2
        if np.max(np.abs(np.rint(self.front) - np.rint(self.back))) > limit * (height - 1):
            raise ValueError(f"{self.name} exceeds the permitted axial slope")


@dataclass(frozen=True)
class Surface:
    """A dense proposal, comparison fields and a review cue in voxels."""
    anchors: Anchors
    depth: np.ndarray
    independent: np.ndarray
    before_order: np.ndarray
    smoothed: np.ndarray
    disagreement: np.ndarray

    def xyz(self, axis, origin_zyx=(0, 0, 0), *, field="depth"):
        """Return XYZ coordinates; origin is the first section of the input slab."""
        if field not in ("depth", "independent", "before_order", "smoothed"):
            raise ValueError("Unknown depth field")
        return xyz_grid(getattr(self, field), self.anchors.start, axis, origin_zyx)


def xyz_grid(depth, start, axis, origin_zyx=(0, 0, 0)):
    if axis not in ("x", "y"):
        raise ValueError("Depth axis must be x or y")
    origin = np.asarray(origin_zyx, dtype=np.float32)
    if origin.shape != (3,) or not np.isfinite(origin).all():
        raise ValueError("Expected a finite origin (z, y, x)")
    z, u = np.indices(depth.shape, dtype=np.float32)
    u += start
    xyz = (depth, u, z) if axis == "x" else (u, depth, z)
    return np.stack(xyz, axis=-1).astype(np.float32) + origin[::-1]

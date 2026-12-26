"""Simulate two user strokes. The only inputs are the two boundary masks."""
from dataclasses import dataclass

from twoslices import Anchors

import numpy as np


@dataclass(frozen=True)
class Strip:
    label: int
    depth: str
    start: int
    stop: int
    u: np.ndarray
    first: np.ndarray
    last: np.ndarray

    def __len__(self):
        return self.stop - self.start

    def as_anchors(self):
        return Anchors(str(self.label), self.start, *self.curves())

    def curves(self):
        u = np.arange(self.start, self.stop)
        return np.interp(u, self.u, self.first), np.interp(u, self.u, self.last)


def _centres(mask: np.ndarray, label: int):
    """Interior of the widest run. Avoid seeding through distinct branches."""
    w = np.full(mask.shape[0], np.nan, float)
    u, d = np.nonzero(mask == label)
    if not len(u):
        return w
    breaks = np.flatnonzero((np.diff(u) != 0) | (np.diff(d) != 1)) + 1
    left, right = np.r_[0, breaks], np.r_[breaks - 1, len(u) - 1]
    cols = np.r_[0, np.flatnonzero(np.diff(u)) + 1]
    first = np.minimum.reduceat(d, cols)
    last = np.maximum.reduceat(d, cols)
    width = np.zeros(len(w), int)
    width[u[cols]] = last - first + 1
    for i in np.argsort(right - left, kind='stable'):
        a, z = left[i], right[i]
        if z > a and width[u[a]] <= 36:
            w[u[a]] = (int(d[a]) + int(d[z])) * 0.5
    return w


def _best_interval(a, b, min_width):
    good = np.flatnonzero(np.isfinite(a) & np.isfinite(b))
    if not len(good):
        return None
    du = np.diff(good)
    jump = np.maximum(abs(np.diff(a[good])), abs(np.diff(b[good])))
    breaks = np.flatnonzero((du > 7) | (jump > 7 + 1.75 * du)) + 1
    pieces = np.split(good, breaks)
    best = max(pieces, key=lambda u: u[-1] - u[0])
    if best[-1] - best[0] + 1 >= min_width:
        return best
    return None


def select(front, back, *, step=8, min_width=64):
    """At most one strip per instance. Choose widest shared span (X depth wins ties)."""
    if front.ndim != 2 or front.shape != back.shape or step < 1 or min_width < 2:
        raise ValueError("Two matching 2D masks, step >= 1 and min_width >= 2 required")
    for label in np.intersect1d(front, back):
        if not label:
            continue
        chosen = None
        for depth, f, b in [('x', front, back), ('y', front.T, back.T)]:
            start, end = _centres(f, label), _centres(b, label)
            good = _best_interval(start, end, min_width)
            if good is None:
                continue
            lo, hi = int(good[0]), int(good[-1])
            knots = np.arange(lo, hi, step)
            nearest = np.abs(good[:, None] - knots).argmin(axis=0)
            idx = np.unique(np.r_[good[nearest], hi])
            candidate = Strip(int(label), depth, lo, hi + 1, idx, start[idx], end[idx])
            if chosen is None or len(candidate) > len(chosen):
                chosen = candidate
        if chosen is not None:
            yield chosen

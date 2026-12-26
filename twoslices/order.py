"""Keep overlapping sheets ordered on a shared, axis-aligned chart."""

import numpy as np
from numba import njit


class CrossingAnchors(ValueError):
    """The two sections disagree about the order of named layers."""


@njit(cache=True)
def _separate(raw, gaps, depth_size):
    """Least-squares projection. Subtract required gaps then pool adjacent violators."""
    layers, rows = raw.shape
    answer = np.empty_like(raw)
    offset = np.zeros(layers)
    for i in range(1, layers):
        offset[i] = offset[i - 1] + gaps[i - 1]
    value = np.empty(layers)
    mass = np.empty(layers, np.int32)
    for t in range(rows):
        count = 0
        for i in range(layers):
            value[count] = raw[i, t] - offset[i]
            mass[count] = 1
            while count and value[count - 1] > value[count]:
                size = mass[count - 1] + mass[count]
                value[count - 1] = (
                    value[count - 1] * mass[count - 1] + value[count] * mass[count]
                ) / size
                mass[count - 1] = size
                count -= 1
            count += 1
        i = 0
        for block in range(count):
            start = max(0.0, min(value[block], depth_size - 1 - offset[-1]))
            for _ in range(mass[block]):
                answer[i, t] = start + offset[i]
                i += 1
    return answer


def constrained(anchors, estimates, depth_size, min_spacing=7.0):
    """Return projected depths, rejecting inconsistent anchor pairs.

    Overlap is checked on every integer column. A pair has to keep its order
    at both ends and across its common span. Gaps are capped at the smaller
    observed endpoint separation to leave the two input curves unchanged.
    """
    if not np.isfinite(min_spacing) or min_spacing <= 0:
        raise ValueError("min_spacing must be finite and positive")
    if len(anchors) != len(estimates) or not anchors:
        raise ValueError("Need one estimated surface per anchor pair")
    fixed = [grid.copy() for grid in estimates]
    if len(fixed) < 2:
        return fixed
    relative_order = set()
    for u in range(min(a.start for a in anchors), max(a.stop for a in anchors)):
        active = [(i, u - a.start) for i, a in enumerate(anchors) if a.start <= u < a.stop]
        if len(active) < 2:
            continue
        active.sort(key=lambda item: estimates[item[0]][0, item[1]])
        raw = np.stack([estimates[i][:, j] for i, j in active])
        diffs = np.diff(raw, axis=0)
        gap = np.minimum(diffs[:, 0], diffs[:, -1])
        if np.any(gap <= 0):
            raise CrossingAnchors(f"Anchor order is ambiguous at column {u}")
        for pos, (i, _) in enumerate(active):
            for j, _ in active[pos + 1:]:
                if (j, i) in relative_order:
                    raise CrossingAnchors(f"The input curves cross near column {u}")
                relative_order.add((i, j))
        required = np.minimum(min_spacing, gap)
        if (diffs >= required[:, None]).all():
            continue
        repaired = _separate(raw, required, depth_size)
        for order, (i, col) in enumerate(active):
            fixed[i][1:-1, col] = repaired[order, 1:-1]
    return fixed

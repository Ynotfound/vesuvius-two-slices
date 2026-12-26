"""Cost passes for a graph surface. Axes are section, column, depth."""

import numpy as np
from numba import njit

from .geometry import STEEP_LIMIT


@njit(cache=True)
def _pass(cost, tilt, pins, z, steep=False):
    """Viterbi recursion from one end. Signed z steps support the reverse pass."""
    height, width, depths = cost.shape
    values = np.full(cost.shape, np.float32(1.0e12), dtype=np.float32)
    parents = np.zeros(cost.shape, dtype=np.int8)
    for u in range(width):
        values[0, u, int(round(pins[u]))] = 0.0
    for t in range(1, height):
        step = z[t] - z[t - 1]
        limit = (STEEP_LIMIT if steep else 2) * abs(step)
        for u in range(width):
            for k in range(depths):
                best = 1.0e12
                move = 0
                arrival = tilt[t, u, k]
                for j in range(max(0, k - limit), min(depths, k + limit + 1)):
                    departure = tilt[t - 1, u, j]
                    shift = k - j
                    if steep:
                        # Measure the squared perpendicular error at both ends
                        # per unit arc length. A weak length term discourages
                        # large excursions around a horizontal fold.
                        p0 = (shift - step * departure)**2 / (1.0 + departure**2)
                        p1 = (shift - step * arrival)**2 / (1.0 + arrival**2)
                        length = np.sqrt(1.0 + (shift / step)**2)
                        penalty = 0.5 * (p0 + p1) / length + 0.001 * shift**2
                        if j == k and (k == 0 or k == depths - 1):
                            # A sheet may leave the field of view and re-enter.
                            penalty = min(penalty, 0.05)
                    else:
                        expected = 0.5 * step * (arrival + departure)
                        penalty = (shift - expected)**2
                    score = values[t - 1, u, j] + penalty
                    if score < best:
                        best = score
                        move = j - k
                values[t, u, k] = best + cost[t, u, k]
                parents[t, u, k] = move
    return values, parents


@njit(cache=True)
def _backtrack(parents, last):
    height, width, _ = parents.shape
    depth = np.empty((height, width), dtype=np.float32)
    for u in range(width):
        k = int(round(last[u]))
        depth[-1, u] = k
        for t in range(height - 1, 0, -1):
            k += parents[t, u, k]
            depth[t - 1, u] = k
    return depth


@njit(cache=True)
def _transport(excess, cross_tilt, columns, decay, cap):
    """Bring the *alternative costs* of other columns into this column's frame."""
    height, width, depths = excess.shape
    result = np.zeros_like(excess)
    for t in range(height):
        for direction in (-1, 1):
            first, stop = (1, width) if direction == 1 else (width - 2, -1)
            prev = np.zeros(depths, dtype=np.float32)
            cur = np.empty(depths, dtype=np.float32)
            for u in range(first, stop, direction):
                v = u - direction
                step = columns[v] - columns[u]
                for k in range(depths):
                    location = k + step * cross_tilt[t, u, k]
                    location = min(max(location, 0.0), depths - 1.0)
                    a = int(location)
                    b = min(a + 1, depths - 1)
                    f = location - a
                    carried = (1 - f) * prev[a] + f * prev[b]
                    local = ((1 - f) * min(excess[t, v, a], cap)
                             + f * min(excess[t, v, b], cap))
                    cur[k] = decay * carried + (1 - decay) * local
                    result[t, u, k] += cur[k]
                prev, cur = cur, prev
    return result


def paths(cost, axial, across, z, columns, front, back, steep=False):
    """Return independent tracks and tracks corrected with transported evidence."""
    forward, parents = _pass(cost, axial, front, z, steep)
    independent = _backtrack(parents, back)
    del parents
    reverse, parents = _pass(cost[::-1], axial[::-1], back, z[::-1], steep)
    del parents
    # Each path visits each row once. Remove the duplicated observation cost.
    # Endpoint offsets are constant over the one feasible endpoint state.
    forward += reverse[::-1]
    del reverse
    forward -= cost
    forward -= forward.min(axis=-1, keepdims=True)
    prior = _transport(forward, across, columns, 0.93, 16.0)
    del forward
    prior *= 0.36
    prior += cost
    _, parents = _pass(prior, axial, front, z, steep)
    return independent, _backtrack(parents, back)

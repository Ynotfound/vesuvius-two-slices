"""Translate two local CT sections or the edges of a grid into tracing inputs."""
import operator
from pathlib import Path

import numpy as np

from .geometry import Anchors
from .storage import read_tifxyz


def layout(ct, axis, z, origin):
    if axis not in ("x", "y"):
        raise ValueError("Choose an X or Y depth chart")
    if len(z) != 2 or len(origin) != 3:
        raise ValueError("Expected a section pair and an origin in ZYX order")
    first, last = map(operator.index, z)
    oz, oy, ox = map(operator.index, origin)
    if not 0 <= first < last - 1 < len(ct) - 1:
        raise ValueError("Use local section numbers with at least one hidden slice")
    if min(oz, oy, ox) < 0 or first + oz <= 0:
        raise ValueError("Use nonnegative global coordinates and a positive first global Z")
    return first, last, (oz, oy, ox)


def parse_job(ct, job):
    axis = job["axis"]
    first, last, origin = layout(ct, axis, job["z"], job.get("origin_zyx", [0, 0, 0]))
    view = ct if axis == "x" else ct.swapaxes(1, 2)
    anchors = []
    for row in job["sheets"]:
        for edge in ("front", "back"):
            points = np.asarray(row[edge], dtype=float)
            if (points.ndim != 2 or points.shape[1] != 2 or (points < 0).any()
                    or (points > np.array(view.shape[1:]) - 1).any()):
                raise ValueError("Anchor coordinates outside the crop")
        a = Anchors.from_knots(row["name"], row["front"], row["back"])
        anchors.append(a)
    if not anchors:
        raise ValueError("No sheets to trace")
    return view[first:last + 1], (origin[0] + first, *origin[1:]), anchors


def import_edges(folder, axis, origin):
    """Import two planar edge rows from a tifxyz grid, never the interior."""
    if axis not in ("x", "y"):
        raise ValueError("Choose depth X or Y")
    xyz, valid, _ = read_tifxyz(folder)
    local = xyz - np.asarray(origin[::-1], np.float32)
    axis_d, axis_u = (0, 1) if axis == "x" else (1, 0)
    lines = []
    for row in (0, -1):
        values = local[row][valid[row]]
        if len(values) < 2:
            raise ValueError("Both outer rows need at least two valid vertices")
        z = int(round(float(values[0, 2])))
        if np.max(abs(values[:, 2] - z)) > 1e-3:
            raise ValueError("Each outer row must be on one integer Z plane")
        lines.append((z, values[:, [axis_u, axis_d]].tolist()))
    (first, a), (last, b) = sorted(lines, key=lambda p: p[0])
    return {"axis": axis, "z": [first, last], "origin_zyx": list(origin),
            "sheets": [{"name": Path(folder).name, "front": a, "back": b}]}

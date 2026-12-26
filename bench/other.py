"""Optional independent comparison. Requires a separate RectoBridge checkout.

Only this adapter is part of Two Slices. See the pinned upstream revision
and license in the comparison notes. No outside code or weights are bundled.
"""
import numpy as np

from .anchors import _centres

REVISION = "4119cb0a983d4cd775e274ac1528485af1898709"


def collar_inputs(strip, outer_front, outer_back):
    """Supply the same knots plus an extra, dense row of approved points per end."""
    zz = np.arange(30, 227, 2)
    uu = np.arange(strip.start, strip.stop, 2)
    z, u = np.broadcast_arrays(zz[:, None], uu[None, :])
    d = np.full(z.shape, np.nan)
    d[1], d[-2] = [line[::2] for line in strip.curves()]
    for i, mask in [(0, outer_front), (-1, outer_back)]:
        view = mask if strip.depth == "x" else mask.T
        d[i] = _centres(view, strip.label)[uu]
    known = np.isfinite(d)
    target = np.zeros_like(known)
    target[2:-2] = True
    components = [d, u, z] if strip.depth == "x" else [u, d, z]
    xyz = np.stack(components, axis=-1).astype(np.float32)
    xyz[~known] = -1
    return xyz, known, target


def convert(ct):
    if ct.dtype == np.uint8:
        return np.ascontiguousarray(ct)
    if ct.dtype.kind == "u" and ct.dtype.itemsize == 2:
        as_byte = (ct >> 8) if ct.max() > 255 else ct
        return np.ascontiguousarray(as_byte, dtype=np.uint8)
    raise ValueError("Unexpected CT dtype")


def run(xyz, known, target, volume):
    from rectobridge import prepare

    plan = prepare(xyz, known, target)
    low, high = plan.bounds()
    before = np.maximum(0, -low[::-1])
    after = np.maximum(0, high[::-1] - volume.shape)
    if max(before.max(), after.max()) > 128:
        raise ValueError("Unexpectedly large CT request")
    # The reference requires a halo. Extend only the edge voxels of this cube.
    pad = np.pad(volume, list(zip(before, after)), mode="edge")
    for key, traced in [("rectobridge", False), ("rectobridge_trace", True)]:
        result = plan.solve(pad, (-before)[::-1], trace=traced)
        yield key, result.xyz[2:-2].copy()

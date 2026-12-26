"""A local slope fit with fixed ends, free sides and a tether to the traced path."""

import numpy as np
from scipy.fft import dct, dst, idct, idst
from scipy.ndimage import map_coordinates


def fit(depth, axial, across, sections):
    """Match the measured tilts without losing the selected winding.

    At each iteration, sample the tilt field on the current mesh. For fixed
    tilts, minimize the squared error of first differences plus a quadratic
    penalty for departing from the path. The interior Laplacian has a sine
    basis along Z and a cosine basis across columns.
    """
    n, width = depth.shape
    z, u = np.indices(depth.shape, dtype=np.float32)
    z = np.interp(z, sections, np.arange(len(sections))).astype(np.float32)
    tether = .012
    gain = 1.1
    along = 4 * np.sin(0.5 * np.pi * np.arange(1, n - 1) / (n - 1)) ** 2
    cross = 4 * np.sin(0.5 * np.pi * np.arange(width) / width) ** 2
    denominator = along[:, None] + cross[None, :] + tether
    q = depth.copy()
    for _ in range(4):
        coords = np.stack([z, u, q])
        gz = map_coordinates(axial, coords, order=1, mode="nearest")
        gu = map_coordinates(across, coords, order=1, mode="nearest")
        dz = (gz[1:] + gz[:-1]) * (gain * 0.5)
        du = (gu[:, 1:] + gu[:, :-1]) * (gain * 0.5)
        rhs = depth * tether
        rhs[:-1] -= dz
        rhs[1:] += dz
        rhs[:, :-1] -= du
        rhs[:, 1:] += du
        rhs[1] += depth[0]
        rhs[-2] += depth[-1]
        coeff = dst(dct(rhs[1:-1], axis=1), type=1, axis=0)
        answer = idct(idst(coeff / denominator, type=1, axis=0), axis=1)
        q[1:-1] += np.clip(.8 * (answer - q[1:-1]), -5.0, 5.0)
    return np.clip(q, 0, axial.shape[-1] - 1)

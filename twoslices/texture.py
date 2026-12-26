"""Geometry previews only. No text extraction or learned ink response."""
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates


def to_byte(image, lo=1, hi=99):
    a, b = np.percentile(image, (lo, hi))
    image = np.array(image, dtype=np.float32, copy=True)
    image -= a
    image *= 255.0 / max(float(b - a), 1e-6)
    return image.clip(0, 255).astype(np.uint8)


def relief_zyx(ct, xyz):
    """Show local variations of CT along a candidate mesh.

    Sample five parallel surfaces in the estimated normal direction. A
    contrast stretch of the local residual makes surface structure visible.
    Coordinates are local XYZ. Invalid samples remain dark.
    """
    xyz = np.asarray(xyz, dtype=np.float32)
    normal = np.cross(np.gradient(xyz, axis=1), np.gradient(xyz, axis=0))
    normal /= np.clip(np.linalg.norm(normal, axis=2, keepdims=True), 1e-6, None)
    layers = []
    for offset in (-2, -1, 0, 1, 2):
        points = xyz + offset * normal
        layers.append(map_coordinates(ct, np.moveaxis(points[..., ::-1], -1, 0),
                                      order=1, mode="nearest", output=np.float32))
    mean = np.mean(layers, axis=0)
    local = gaussian_filter(mean, .55) - gaussian_filter(mean, 4.0)
    valid = np.all((xyz >= 0) & (xyz <= np.array(ct.shape[::-1]) - 1), axis=2)
    return np.where(valid, to_byte(local, 1, 99), 0).astype(np.uint8)

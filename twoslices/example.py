"""A local synthetic CT phantom with a bright neighbor and a weak section."""
import numpy as np
from scipy.ndimage import gaussian_filter


def phantom(seed=55):
    """Return a ZYX intensity image, a small job dictionary and two exact sheets."""
    rng = np.random.default_rng(seed)
    height, width, depth = 153, 145, 144
    z, y = np.indices((height, width), dtype=np.float32)
    base = 49.0 + 10.5 * np.sin(0.057 * z + 0.018 * y)
    base += 0.18 * (y - 65) + 5.5 * np.sin(0.078 * y - 0.026 * z)
    bulge = np.exp(-((z - 82) / 26)**2 - ((y - 78) / 27)**2)
    gap = 19 - 10.5 * bulge + 1.8 * np.cos(0.06 * y + 0.02 * z)
    sheets = [base - 21, base, base + gap, base + gap + 20, base + gap + 39]
    image = np.full((height, width, depth), 35, dtype=np.float32)
    x = np.arange(depth, dtype=np.float32)
    for i, patch in enumerate(sheets):
        texture = (gaussian_filter(rng.normal(size=z.shape), (0.7, 6.0))
                   + gaussian_filter(rng.normal(size=z.shape), (7.0, 0.9)))
        amplitude = (132 if i != 2 else 172) * (1.0 + 0.56 * texture)
        if i == 1:
            amplitude *= 1.0 - 0.93 * bulge
        profile = (x - patch[..., None]) / 2.6
        image += amplitude[..., None] * np.exp(-0.5 * profile**2)
    image += rng.normal(0, 17.0, image.shape)
    z0, z1 = 8, 144
    knots = np.arange(8, 137, 8)

    def curve(patch, k):
        return [[int(u), round(float(patch[k, u]), 2)] for u in knots]

    specs = [
        {"name": name, "front": curve(p, z0), "back": curve(p, z1)}
        for name, p in zip(("Faint sheet", "Bright neighbor"), sheets[1:3])]
    inputs = {"z": [z0, z1], "axis": "x", "origin_zyx": [1000, 2000, 3000],
              "sheets": specs}
    truth = np.stack([p[z0:z1 + 1, 8:137] for p in sheets[1:3]])
    return image.clip(0, 255).astype(np.uint8), inputs, truth

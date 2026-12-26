"""Local CT arrays and the single-channel TIFF grid format used by VC3D."""
import gzip
import io
import json
from math import prod
from pathlib import Path
import re
import uuid

import numpy as np
import tifffile


def decode_nrrd(buf, *, cube=False):
    """Read an attached raw or gzip uint8/uint16 NRRD, ignoring world metadata.

    The public Scroll 1 instance archive is serialized with Z as the fastest
    axis. Generic scalar NRRD files default to X fastest. Neither convention
    follows from the array dimensions of a cubic volume.
    """
    split = re.search(rb"\r?\n\r?\n", buf[:1024 * 1024])
    if not split or not buf.startswith(b"NRRD000"):
        raise ValueError("Missing NRRD header or header exceeds one MiB")
    meta = {}
    for line in buf[:split.start()].splitlines()[1:]:
        if not line or line.startswith(b"#") or b":=" in line:
            continue
        key, sep, value = line.partition(b":")
        if sep:
            meta[key.strip().lower()] = value.strip().lower()
    forbidden = (b"data file", b"datafile", b"byte skip", b"line skip",
                 b"byteskip", b"lineskip")
    if any(k in meta for k in forbidden):
        raise ValueError("Only attached NRRDs with no skips are supported")
    sizes = tuple(map(int, meta.get(b"sizes", b"").split()))
    if (meta.get(b"dimension") != b"3" or len(sizes) != 3 or min(sizes) <= 0
            or prod(sizes) > 64_000_000):
        raise ValueError("Expected a local scalar volume up to 64 million voxels")
    kinds = {b"uint8": "u1", b"unsigned char": "u1", b"uchar": "u1",
             b"uint16": "u2", b"unsigned short": "u2", b"ushort": "u2"}
    if meta.get(b"type") not in kinds:
        raise ValueError("Expected unsigned 8-bit or unsigned 16-bit intensities")
    order = {b"little": "<", b"big": ">"}.get(meta.get(b"endian", b"little"))
    if order is None:
        raise ValueError("Unrecognized NRRD byte order")
    dtype = np.dtype(order + kinds[meta[b"type"]])
    size = prod(sizes) * dtype.itemsize
    data = memoryview(buf)[split.end():]
    encoding = meta.get(b"encoding")
    if encoding in (b"gzip", b"gz"):
        with gzip.GzipFile(fileobj=io.BytesIO(data)) as compressed:
            data = compressed.read(size + 1)
    elif encoding != b"raw":
        raise ValueError("Expected raw or gzip NRRD data")
    if len(data) != size:
        raise ValueError("Unexpected NRRD size")
    volume = np.frombuffer(data, dtype=dtype).reshape(sizes[::-1])
    return volume.transpose(2, 1, 0) if cube else volume


def read_volume(path, *, cube=False):
    """Return data as ZYX. Pass cube=True only for the Scroll 1 instance NRRDs."""
    path = Path(path)
    if path.suffix.lower() == ".npy" and not cube:
        data = np.load(path, allow_pickle=False, mmap_mode="r")
        if data.ndim != 3 or data.dtype.kind not in "uif":
            raise ValueError("Expected a real ZYX array")
        return data
    if path.suffix.lower() == ".nrrd" and path.stat().st_size <= 135_000_000:
        return decode_nrrd(path.read_bytes(), cube=cube)
    raise ValueError("Use a ZYX .npy or an attached .nrrd file (<=135 MB)")


def write_tifxyz(folder, xyz, *, scale=(1.0, 1.0), valid=None):
    """Create a fresh folder of XYZ planes. Never replace an existing mesh."""
    folder = Path(folder)
    xyz = np.array(xyz, dtype=np.float32, copy=True)
    if xyz.ndim != 3 or xyz.shape[-1] != 3 or min(xyz.shape[:2]) < 2:
        raise ValueError("Expected an H by W array of XYZ vertices")
    if valid is None:
        valid = np.ones(xyz.shape[:2], dtype=bool)
    valid = np.asarray(valid, bool)
    scale = np.asarray(scale, float)
    if valid.shape != xyz.shape[:2] or not valid.any():
        raise ValueError("Supply a matching validity map with at least one vertex")
    if scale.shape != (2,) or not np.isfinite(scale).all() or np.min(scale) <= 0:
        raise ValueError("Scale is two positive grid densities")
    points = xyz[valid]
    if not np.isfinite(points).all() or (points < 0).any() or (points[:, 2] <= 0).any():
        raise ValueError("Use global voxel coordinates with X,Y >= 0 and Z > 0")
    xyz[~valid] = -1
    meta = {"format": "tifxyz", "type": "seg", "uuid": str(uuid.uuid4()),
            "scale": scale.tolist(), "bbox": [points.min(0).tolist(), points.max(0).tolist()]}
    folder.mkdir(parents=True, exist_ok=False)
    for k, name in enumerate("xyz"):
        tifffile.imwrite(folder / f"{name}.tif", np.ascontiguousarray(xyz[..., k]),
                         photometric="minisblack", metadata=None, compression=None)
    (folder / "meta.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf8")


def read_tifxyz(folder):
    """Read XYZ and effective validity, including positive Z and optional mask."""
    folder = Path(folder)
    meta = json.loads((folder / "meta.json").read_text(encoding="utf8"))
    scale = np.asarray(meta.get("scale"), float)
    if (meta.get("format") != "tifxyz" or scale.shape != (2,)
            or not np.isfinite(scale).all() or np.min(scale) <= 0):
        raise ValueError("Expected tifxyz metadata with two positive scales")
    xyz = np.stack([tifffile.imread(folder / f"{k}.tif") for k in "xyz"], axis=-1)
    if xyz.ndim != 3 or xyz.dtype.kind not in "iuf":
        raise ValueError("Expected three single-channel coordinate TIFFs")
    xyz = xyz.astype(np.float32)
    valid = np.isfinite(xyz).all(axis=-1) & (xyz[..., 2] > 0) & (xyz[..., 0] != -1)
    mask_path = folder / "mask.tif"
    if mask_path.exists():
        mask = tifffile.imread(mask_path)
        if mask.ndim == 3:
            mask = mask[..., 0]
        h, w = valid.shape
        if mask.ndim != 2 or mask.shape[0] % h or mask.shape[1] % w:
            raise ValueError("Unexpected validity mask resolution")
        valid &= (mask.reshape(h, mask.shape[0] // h, w, mask.shape[1] // w)
                  .min(axis=(1, 3)) >= 255)
    xyz[~valid] = -1
    return xyz, valid, meta

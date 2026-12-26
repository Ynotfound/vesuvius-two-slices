"""Optional second lookup of every prediction via pynrrd and direct XYZ indexing."""
import argparse
import io
import json
from pathlib import Path
from zipfile import ZipFile

import nrrd
import numpy as np

from .data import Archive, partition


def recount(labels, row, mesh, paired, cache):
    """No calls to the tracer, grid converter, metrics module or summary code."""
    target, start, stop = row["label"], row["start"], row["stop"]
    axis_x = row["axis"] == "x"
    step = 2 if paired else 1
    z = np.arange(32 + step, 224, step)[:, None]
    u = np.arange(start, stop, step)[None, :]
    if mesh.ndim == 2:
        if mesh.shape != (193, stop - start):
            raise ValueError("Unexpected grid size")
        d = mesh[step:-1:step, ::step]
        x0, y0 = (d, u) if axis_x else (u, d)
        z0 = z
    else:
        if not paired or mesh.shape != (len(z), u.size, 3):
            raise ValueError("Unexpected comparison grid")
        x0, y0, z0 = np.moveaxis(mesh, -1, 0)
    z1, y1, x1 = [np.round(a).astype(np.int32) for a in (z0, y0, x0)]
    inside = ((z1 >= 0) & (z1 < 256) & (y1 >= 0) & (y1 < 256) & (x1 >= 0) & (x1 < 256))
    ids = labels[z1.clip(0, 255), y1.clip(0, 255), x1.clip(0, 255)]
    ids[~inside] = 0
    if paired not in cache:
        rays = labels[z, u, :] if axis_x else labels[z, :, u]
        cache[paired] = np.max(rays == target, axis=-1)
    support = cache[paired]
    hit = ids == target
    wrong = (ids != 0) & ~hit
    # Six identical nonzero entries, computed as extrema on sliding windows.
    intervals = np.lib.stride_tricks.sliding_window_view(ids * (wrong & support), 6, axis=0)
    lo = intervals.min(axis=2)
    runs = (lo == intervals.max(axis=2)) & (lo > 0)
    return dict(total=hit.size, visible=int(support.sum()), hit=int(hit[support].sum()),
                wrong=int(wrong[support].sum()), hit_all=int(hit.sum()), wrong_all=int(wrong.sum()),
                outside=int((~inside).sum()), columns=hit.shape[1], sustained=int(runs.any(axis=0).sum()))


def audit(folder, archive):
    src = Archive(archive)
    files = sorted(folder.glob("?????_?????_?????.json"))
    if not files:
        raise ValueError("Missing results")
    expected = src.cubes(partition(files[0].stem))
    if [p.stem for p in files] != expected:
        raise ValueError("This audit expects an entire split")
    checks = 0
    with ZipFile(archive) as z:
        for path in files:
            raw = io.BytesIO(z.read(src.members[path.stem]["mask"]))
            header = nrrd.read_header(raw)
            labels = nrrd.read_data(header, raw, index_order="F")
            table = json.loads(path.read_text(encoding="utf8"))
            for row in table["strips"]:
                tag = f"{path.stem}_{row['label']}"
                with np.load(folder / "local" / (tag + ".npz"), allow_pickle=False) as f:
                    arrays = dict(f)
                cache = {}
                for panel in ("full", "paired"):
                    for name, stored in row.get(panel, {}).items():
                        result = recount(labels, row, arrays[name], panel == "paired", cache)
                        if stored != result:
                            raise ValueError(f"Mismatch in {tag}, {panel}, {name}: {result} vs {stored}")
                        checks += 1
            print(path.stem, "checked", checks, "records so far", flush=True)
    return checks


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results", type=Path)
    p.add_argument("--archive", required=True, type=Path)
    args = p.parse_args()
    print(audit(args.results, args.archive), "records verified")

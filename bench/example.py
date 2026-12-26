"""Export a usable surface and local review from the same two public endpoint masks."""
import argparse
from pathlib import Path
import json

import numpy as np

from .anchors import select
from .data import Archive
from twoslices.cli import solve
from twoslices.report import pick_page


def inputs(xy_first, xy_last, origin, label, one=False):
    strips = list(select(xy_first, xy_last))
    first = next((s for s in strips if s.label == label), None)
    if first is None:
        raise ValueError(f"Choose an eligible label from {[s.label for s in strips]}")
    selected = [first]
    if not one:
        selected += [s for s in strips if s.depth == first.depth and s.label != label]
    sheets = []
    for s in selected:
        front = np.column_stack([s.u, s.first])
        back = np.column_stack([s.u, s.last])
        sheets.append({"name": f"Sheet {s.label}", "front": front.tolist(), "back": back.tolist()})
    return {"z": [32, 224], "axis": first.depth, "origin_zyx": origin, "sheets": sheets}


def join_x(archive, name):
    """Two neighboring development blocks. Use byte intensity on each side."""
    z, y, x = map(int, name.split("_"))
    right = f"{z:05d}_{y:05d}_{x+256:05d}"
    if right not in archive.members:
        raise ValueError("No adjacent cube in positive X")
    blocks = [archive.read(key) for key in (name, right)]
    arrays = []
    for image, _ in blocks:
        if image.dtype.itemsize == 2:
            image = (image >> 8).astype(np.uint8) if image.max() > 255 else image.astype(np.uint8)
        arrays.append(image)
    ct = np.concatenate(arrays, axis=2)
    boundaries = np.concatenate([m[[32, 224]] for _, m in blocks], axis=2)
    return ct, boundaries


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--cube", default="10192_04304_03024")
    parser.add_argument("--label", type=int, default=37)
    parser.add_argument("--join-x", action="store_true", help="Include the next cube along X")
    parser.add_argument("--one", action="store_true", help="Trace only the selected sheet")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    archive = Archive(args.archive)
    name = args.cube
    if name not in archive.members:
        parser.error("Unknown cube")
    if args.join_x:
        ct, ends = join_x(archive, name)
    else:
        ct, labels = archive.read(name)
        ends = labels[[32, 224]]
        del labels
    origin = list(map(int, name.split("_")))
    job = inputs(ends[0], ends[1], origin, args.label, args.one)
    result = solve(ct, job, args.out)
    np.save(args.out / "scan.npy", ct, allow_pickle=False)
    (args.out / "anchors.json").write_text(json.dumps(job, indent=2) + "\n", encoding="utf8")
    pick_page(ct, 32, 224, job["axis"], origin, args.out / "mark.html")
    for sheet in result:
        print(sheet.anchors.name, sheet.depth.shape, "vertices")
    print(args.out / "review.html")


if __name__ == "__main__":
    main()

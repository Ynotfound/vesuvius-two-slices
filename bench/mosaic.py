"""Verify the exported two-cube development example and compare the same span."""
import argparse
import json
from pathlib import Path

import numpy as np

from twoslices import bridge
from twoslices.inputs import parse_job
from twoslices.storage import read_tifxyz

from . import other
from .anchors import select
from .data import Archive
from .example import join_x
from .figures import comparison
from .metrics import Reference
from .views import Case


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("example", type=Path, help="Directory from bench.example --join-x --one")
    p.add_argument("--archive", required=True, type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--external", action="store_true")
    p.add_argument("--dpi", type=int, default=150)
    args = p.parse_args()

    cube = "10192_04304_03024"
    adjacent = "10192_04304_03280"
    archive = Archive(args.archive)
    ct, ends = join_x(archive, cube)
    s = next(s for s in select(*ends) if s.label == 37)
    job = json.loads((args.example / "anchors.json").read_text(encoding="utf8"))
    if job["origin_zyx"] != [10192, 4304, 3024] or job["z"] != [32, 224]:
        raise ValueError("Use the default development example with --join-x --one")
    slab, origin, curves = parse_job(ct, job)
    if len(curves) != 1 or job["axis"] != s.depth or s.depth != "y":
        raise ValueError("Use a single Y-depth sheet")
    actual = bridge(slab, curves)[0]
    del slab
    xyz, valid, _ = read_tifxyz(args.example / "sheet_001.tifxyz")
    if not valid.all() or xyz.shape != (193, len(s), 3):
        raise ValueError("Incomplete tifxyz")
    np.testing.assert_array_equal(xyz, actual.xyz("y", origin))
    np.testing.assert_array_equal(xyz[0, :, 0], np.arange(s.start, s.stop) + origin[2])
    np.testing.assert_array_equal(xyz[:, 0, 2], np.arange(193) + origin[0])
    np.testing.assert_allclose(xyz[[0, -1], :, 1] - origin[1], s.curves(), atol=.0005)
    ct_labels = np.concatenate([archive.read(name)[1] for name in (cube, adjacent)], axis=2)
    ref = Reference(ct_labels, s)
    pred = {"independent": actual.independent, "two_slices": actual.depth}
    main_scores = {key: ref.depth(grid) for key, grid in pred.items()}
    seam = 256 - s.start
    if not 8 < seam < len(s) - 8:
        raise ValueError("The selected chart must span the cube boundary")
    strip = slice(seam - 8, seam + 8)
    on = ref.support[:, strip]
    seam_rates = {}
    for key, q in pred.items():
        idx = np.rint(q[1:-1, strip]).astype(np.int32)
        ids = np.take_along_axis(ref.rays[:, strip], idx[..., None], axis=2)[..., 0]
        seam_rates[key] = {"visible": int(on.sum()), "total": on.size,
                           "hit": int((ids == s.label).sum()),
                           "wrong": int(((ids > 0) & (ids != s.label) & on).sum()),
                           "largest_depth_step_at_seam": float(abs(q[:, seam] - q[:, seam-1]).max())}
    pair = {key: ref.xyz(actual.xyz("y", (32, 0, 0), field=field)[2:-1:2, ::2])
            for key, field in (("independent", "independent"), ("two_slices", "depth"))}
    if args.external:
        inputs = other.collar_inputs(s, ct_labels[30], ct_labels[226])
        for key, mesh in other.run(*inputs, ct):
            pred[key] = mesh
            pair[key] = ref.xyz(mesh)
    stats = {"axis": s.depth, "label": s.label, "start": s.start, "stop": s.stop,
             "cubes": [cube, adjacent], "vertices": valid.size, "full": main_scores,
             "paired": pair, "seam": seam_rates, "origin_zyx": origin}
    args.out.mkdir(parents=True, exist_ok=False)
    text = json.dumps(stats, indent=2) + "\n"
    (args.out / "joined.json").write_text(text, encoding="utf8")
    print(text)
    comparison(Case(cube + "  +  X NEIGHBOR", stats), "One surface across two development cubes",
               pred, ct, ct_labels, args.out / "joined.png", args.dpi)


if __name__ == "__main__":
    main()

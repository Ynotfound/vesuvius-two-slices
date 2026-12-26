"""Run the predeclared Scroll 1 experiment on a local, checksum-pinned ZIP."""
import argparse
import json
from pathlib import Path
import time

import numpy as np

from twoslices import CrossingAnchors, bridge, xyz_grid
from twoslices.order import constrained
from . import other
from .anchors import select
from .data import Archive, SHA256
from .metrics import Reference, ordering

METHODS = ("linear", "independent", "independent_ordered", "no_transport", "transport", "two_slices")


def estimate(volume, strips, report):
    """Accept only the image and the two boundary curves."""
    anchors = [s.as_anchors() for s in strips]
    try:
        result = bridge(volume, anchors)
        ordered = constrained(anchors, [r.independent for r in result], volume.shape[-1])
        no_transport = [r.smoothed for r in result]
    except CrossingAnchors as problem:
        # No dropped cases. Every output is still scored, with the conflict recorded.
        report["conflicts"].append(str(problem))
        result = [bridge(volume, [a])[0] for a in anchors]
        ordered = [r.independent for r in result]
        no_transport = [r.smoothed for r in result]
    records = []
    for r, control, smoothed in zip(result, ordered, no_transport):
        linear = np.linspace(r.anchors.front, r.anchors.back, len(volume), dtype=np.float32)
        surfaces = (linear, r.independent, control, smoothed, r.before_order, r.depth)
        records.append(dict(zip(METHODS, surfaces)))
    return records


def _risk(strips, records, references):
    # The score is computed over the complete mesh, never on an accepted subset.
    # This auxiliary ranking tests whether manual reviewers get a useful hint.
    rows = []
    for strip, record, ref in zip(strips, records, references):
        raw = record["no_transport"]
        shared = record["transport"]
        final = record["two_slices"]
        cue = np.maximum(abs(raw - shared), abs(final - shared))[1:-1]
        indices = np.rint(final[1:-1]).astype(np.int32)
        label = np.take_along_axis(ref.rays, indices[..., None], axis=2)[..., 0]
        wrong = (label > 0) & (label != strip.label)
        flagged = cue >= 4.0
        rows.append({"flagged": int(flagged.sum()), "wrong_flagged": int((flagged & wrong).sum())})
    return rows


def evaluate(cube, ct, labels, *, external=False, local=None):
    result = {"cube": cube, "archive": SHA256, "strips": [], "order": [],
              "conflicts": [], "external_errors": [], "external": other.REVISION if external else None}
    # Only these two planes enter selection. No internal mask statistic is
    # consulted to decide whether to attempt a repair.
    strips = list(select(labels[32].copy(), labels[224].copy()))
    volume = other.convert(ct) if external else None
    secs = 0.0
    for axis in ("x", "y"):
        group = [s for s in strips if s.depth == axis]
        if not group:
            continue
        chart = ct if axis == "x" else ct.swapaxes(1, 2)
        t0 = time.perf_counter()
        estimates = estimate(chart[32:225], group, result)
        secs += time.perf_counter() - t0
        for key in METHODS:
            nums = ordering(group, [p[key] for p in estimates])
            result["order"].append({"axis": axis, "method": key, **nums})
        refs = [Reference(labels, s) for s in group]
        risks = _risk(group, estimates, refs)
        for strip, pred, ref, risk in zip(group, estimates, refs, risks):
            case = {"label": strip.label, "axis": axis, "start": strip.start, "stop": strip.stop,
                    "knots": len(strip.u), "risk": risk,
                    "full": {key: ref.depth(q) for key, q in pred.items()}}
            extras = {}
            if external:
                # Give the comparator its required extra collar, outside the gap.
                args = other.collar_inputs(strip, labels[30].copy(), labels[226].copy())
                case["extra_collar"] = int(args[1][[0, -1]].sum())
                try:
                    extras = dict(other.run(*args, volume))
                except ValueError as problem:
                    result["external_errors"].append([strip.label, str(problem)])
                if extras:
                    xyz = {k: xyz_grid(q, strip.start, axis, (32, 0, 0))[2:-1:2, ::2]
                           for k, q in pred.items()}
                    case["paired"] = {k: ref.xyz(v) for k, v in {**xyz, **extras}.items()}
            if local:
                np.savez_compressed(local / f"{cube}_{strip.label}.npz", **pred, **extras)
            result["strips"].append(case)
    return result, secs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--split", choices=("dev", "val", "test"), required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--external", action="store_true", help="Also run RectoBridge default and trace")
    parser.add_argument("--keep-arrays", action="store_true", help="Keep local proposals for inspection")
    parser.add_argument("--cube", help="Run just this one cube from the selected split")
    args = parser.parse_args()
    source = Archive(args.archive)
    cubes = source.cubes(args.split)
    if args.external:
        import rectobridge
        if not callable(rectobridge.prepare):
            raise RuntimeError("Check the external comparator installation")
    if args.cube:
        if args.cube not in cubes:
            parser.error("Cube outside split")
        cubes = [args.cube]
    args.out.mkdir(parents=True, exist_ok=False)
    local = None
    if args.keep_arrays:
        local = args.out / "local"
        local.mkdir()
    for i, cube in enumerate(cubes, 1):
        mark = time.perf_counter()
        data, secs = evaluate(cube, *source.read(cube), external=args.external, local=local)
        (args.out / (cube + ".json")).write_text(json.dumps(data, indent=1) + "\n", encoding="utf8")
        print(f"{i}/{len(cubes)} {cube} {len(data['strips'])} strips, "
              f"{len(data['conflicts'])} conflicts, {len(data['external_errors'])} external errors, "
              f"{secs:.2f} s tracer, {time.perf_counter() - mark:.2f} s total", flush=True)


if __name__ == "__main__":
    main()

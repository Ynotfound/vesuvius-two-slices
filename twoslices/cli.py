"""Trace papyrus between two CT sections. All data stays local."""
import argparse
import json
from pathlib import Path

import numpy as np

from .core import bridge
from .example import phantom
from .inputs import import_edges, layout, parse_job
from .report import pick_page, review_page
from .storage import read_volume, write_tifxyz


def solve(ct, job, out, *, review=True):
    out = Path(out)
    if out.exists():
        raise FileExistsError(f"Choose a new output directory. Already present: {out}")
    slab, origin, anchors = parse_job(ct, job)
    result = bridge(slab, anchors)
    out.mkdir(parents=True, exist_ok=False)
    summaries = []
    for i, surface in enumerate(result, 1):
        tag = f"sheet_{i:03d}"
        xyz = surface.xyz(job["axis"], origin)
        write_tifxyz(out / (tag + ".tifxyz"), xyz)
        np.save(out / (tag + "_disagreement.npy"), surface.disagreement, allow_pickle=False)
        summaries.append({
            "name": surface.anchors.name, "mesh": tag + ".tifxyz",
            "grid_rows_columns": list(surface.depth.shape),
            "review_cells_ge_4_voxels": int(np.sum(surface.disagreement >= 4.0)),
            "max_disagreement_voxels": float(np.max(surface.disagreement))})
    summary = {"origin_zyx": origin, "input": job, "sheets": summaries}
    (out / "trace.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n",
                                     encoding="utf8")
    if review:
        review_page(slab, result, job["axis"], origin, out / "review.html")
    return result


def _input(parser, geometry=False):
    parser.add_argument("volume", type=Path, help="Local ZYX .npy or attached NRRD")
    parser.add_argument("--scroll1", action="store_true",
                        help="For instance archive NRRDs only, Z stored fastest")
    if geometry:
        parser.add_argument("--axis", choices=("x", "y"), required=True, help="Depth coordinate")
        parser.add_argument("--origin", type=int, nargs=3, default=[0, 0, 0], metavar=("Z", "Y", "X"),
                            help="Full-volume ZYX position of crop[0,0,0]")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    commands = p.add_subparsers(dest="action", required=True)
    demo = commands.add_parser("demo", help="Generate and solve a synthetic case")
    demo.add_argument("out", type=Path)
    pick = commands.add_parser("pick", help="Create an offline two-section annotation page")
    _input(pick, True)
    pick.add_argument("--z", type=int, nargs=2, required=True, metavar=("FIRST", "LAST"))
    pick.add_argument("out", type=Path, help="A new .html file")
    trace = commands.add_parser("trace", help="Bridge the curves in a JSON input")
    _input(trace)
    trace.add_argument("anchors", type=Path)
    edges = commands.add_parser("edges", help="Bridge the outer rows of a Z-aligned tifxyz")
    _input(edges, True)
    edges.add_argument("mesh", type=Path)
    for cmd in (trace, edges):
        cmd.add_argument("out", type=Path, help="New output directory")
        cmd.add_argument("--no-review", action="store_true", help="Skip the embedded CT viewer")
    args = p.parse_args(argv)
    try:
        if args.action == "demo":
            ct, job, truth = phantom()
            results = solve(ct, job, args.out)
            np.save(args.out / "scan.npy", ct, allow_pickle=False)
            (args.out / "anchors.json").write_text(json.dumps(job, indent=2) + "\n", encoding="utf8")
            pick_page(ct, *job["z"], job["axis"], job["origin_zyx"], args.out / "mark.html")
            for s, exact in zip(results, truth):
                mae = np.mean(np.abs(s.depth - exact))
                print(f"{s.anchors.name}   mean absolute depth error {mae:.3f} voxels")
        else:
            ct = read_volume(args.volume, cube=args.scroll1)
            if args.action == "pick":
                start, end, origin = layout(ct, args.axis, args.z, args.origin)
                pick_page(ct, start, end, args.axis, origin, args.out)
            else:
                if args.action == "trace":
                    job = json.loads(args.anchors.read_text(encoding="utf-8-sig"))
                else:
                    job = import_edges(args.mesh, args.axis, args.origin)
                solve(ct, job, args.out, review=not args.no_review)
        print(args.out)
    except (ValueError, TypeError, OSError, KeyError, OverflowError) as problem:
        p.error(str(problem))

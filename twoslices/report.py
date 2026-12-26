"""Self-contained inspection pages. No network access, links or remote scripts."""
import base64
import json
from importlib.resources import files
from pathlib import Path

import numpy as np

from .texture import relief_zyx, to_byte


def _pack(a, dtype="u1"):
    return base64.b64encode(np.ascontiguousarray(a, dtype=dtype)).decode("ascii")


def _page(kind, data, output):
    root = files("twoslices").joinpath("web")
    page = root.joinpath(kind + ".html").read_text(encoding="utf8")
    css = root.joinpath("design.css").read_text(encoding="utf8")
    canvas = root.joinpath("canvas.js").read_text(encoding="utf8")
    # Names can be supplied by a local job. Never treat them as markup.
    payload = json.dumps(data, separators=(",", ":"), allow_nan=False).replace("<", "\\u003c")
    html = page.replace("/*STYLE*/", css).replace("/*CANVAS*/", canvas).replace("/*DATA*/", payload)
    with Path(output).open("x", encoding="utf8") as f:
        f.write(html)


def pick_page(ct, start, end, axis, origin, output):
    data = {"axis": axis, "z": [start, end], "origin": list(origin),
            "h": ct.shape[1], "w": ct.shape[2],
            "image": _pack(to_byte(ct[[start, end]]))}
    _page("pick", data, output)


def review_page(slab, surfaces, axis, origin, output):
    ct = slab if axis == "x" else slab.swapaxes(1, 2)
    data = {"axis": axis, "origin": list(origin),
            "n": len(ct), "h": ct.shape[1], "w": ct.shape[2],
            "image": _pack(to_byte(ct)), "sheets": []}
    for surface in surfaces:
        a = surface.anchors
        xyz = surface.xyz(axis)
        data["sheets"].append({
            "name": a.name, "start": a.start, "width": len(a.front),
            "depth": _pack(surface.depth, "<f4"),
            "independent": _pack(surface.independent, "<f4"),
            "signal": _pack(relief_zyx(ct, xyz)),
            "diff": _pack(surface.disagreement, "<f4"),
            "peak": int(surface.disagreement.argmax())
        })
    _page("review", data, output)

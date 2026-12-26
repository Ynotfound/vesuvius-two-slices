import gzip
import io
import json
from pathlib import Path
import tempfile
import unittest
from contextlib import redirect_stdout

import numpy as np
import tifffile

from twoslices import xyz_grid
from twoslices.cli import main, solve
from twoslices.inputs import import_edges, layout, parse_job
from twoslices.report import pick_page
from twoslices.storage import decode_nrrd, read_tifxyz, read_volume, write_tifxyz


def dummy_nrrd(x, compression):
    head = (f"NRRD0004\ntype: uint16\nencoding: {compression}\n"
            "dimension: 3\nsizes: 2 3 4\nendian: big\n\n").encode("ascii")
    data = x.astype(">u2").tobytes()
    return head + (gzip.compress(data) if compression == "gzip" else data)


class TestIO(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def test_decode_axes(self):
        a = np.arange(24).reshape(4, 3, 2)
        for fmt in ("raw", "gzip"):
            buf = dummy_nrrd(a, fmt)
            np.testing.assert_array_equal(decode_nrrd(buf), a)
            np.testing.assert_array_equal(decode_nrrd(buf, cube=True), a.transpose(2, 1, 0))

    def test_nrrd_limits(self):
        b = dummy_nrrd(np.arange(24), "raw")
        for bad in (b[:-1], b + b"\0", b.replace(b"endian:", b"data file: local\nendian:"),
                    b.replace(b"2 3 4", b"25000 25000 2"), b.replace(b"uint16", b"int8")):
            with self.assertRaises(ValueError):
                decode_nrrd(bad)

    def test_tifxyz_roundtrip(self):
        values = np.arange(15, dtype=np.float32).reshape(5, 3) + .25
        for axis in ("x", "y"):
            path = self.root / (axis + ".tifxyz")
            grid = xyz_grid(values, 5, axis, (30, 40, 50))
            write_tifxyz(path, grid)
            loaded, valid, meta = read_tifxyz(path)
            np.testing.assert_array_equal(loaded, grid)
            self.assertTrue(valid.all())
            self.assertEqual(meta["format"], "tifxyz")
            self.assertEqual(meta["scale"], [1., 1.])
            self.assertEqual(meta["bbox"], [grid[0, 0].tolist(), grid[-1, -1].tolist()])
            self.assertEqual(loaded.dtype, np.float32)
            for k, name in enumerate(("x", "y", "z")):
                with tifffile.TiffFile(path / (name + ".tif")) as f:
                    self.assertEqual(f.pages[0].samplesperpixel, 1)
                    np.testing.assert_equal(f.asarray(), grid[..., k])
            job = import_edges(path, axis, (25, 40, 50))
            self.assertEqual(job["z"], [5, 9])
            self.assertEqual(job["sheets"][0]["front"][0], [5., .25])
            with self.assertRaises(FileExistsError):
                write_tifxyz(path, grid)

    def test_mask_and_sentinel(self):
        points = xyz_grid(np.ones((6, 4)), 1, "y", (2, 3, 4))
        valid = np.ones((6, 4), bool)
        valid[4, 2] = False
        out = self.root / "masked"
        write_tifxyz(out, points, valid=valid)
        mask = np.full((12, 8), 255, dtype=np.uint8)
        mask[1, 3] = 0
        tifffile.imwrite(out / "mask.tif", mask)
        loaded, ok, _ = read_tifxyz(out)
        self.assertEqual(int(ok.sum()), 22)
        np.testing.assert_equal(loaded[0, 1], [-1, -1, -1])
        np.testing.assert_equal(loaded[4, 2], [-1, -1, -1])
        with self.assertRaises(ValueError):
            write_tifxyz(self.root / "bad", xyz_grid(np.ones((2, 2)), 0, "x"))

    def test_nonplanar_rows_blocked(self):
        points = xyz_grid(np.ones((6, 4)), 1, "x", (2, 3, 4))
        points[0, 0, 2] += .1
        out = self.root / "bad"
        write_tifxyz(out, points)
        with self.assertRaises(ValueError):
            import_edges(out, "x", (0, 0, 0))

    def test_trace_xy_and_reimport(self):
        h, w, d = 23, 24, 32
        signal = np.zeros((h, w, d), np.uint8)
        signal[:, :, 9:14] = 230
        for axis in ("x", "y"):
            source = signal if axis == "x" else signal.transpose(0, 2, 1)
            volume = self.root / (axis + ".npy")
            np.save(volume, source)
            job = {"axis": axis, "z": [3, 19], "origin_zyx": [5, 6, 7], "sheets": [
                {"name": "</script><img>", "front": [[2, 11], [20, 11]],
                 "back": [[2, 11], [20, 11]]}]}
            anchors = self.root / (axis + ".json")
            anchors.write_text(json.dumps(job), encoding="utf8")
            out = self.root / (axis + "-out")
            with redirect_stdout(io.StringIO()):
                main(["trace", str(volume), str(anchors), str(out)])
            mesh = out / "sheet_001.tifxyz"
            xyz, ok, _ = read_tifxyz(mesh)
            self.assertTrue(ok.all())
            self.assertEqual(xyz.shape, (17, 19, 3))
            np.testing.assert_allclose(xyz[0, 0], [18, 8, 8] if axis == "x" else [9, 17, 8])
            html = (out / "review.html").read_text(encoding="utf8")
            self.assertNotIn("</script><img>", html)
            self.assertNotIn("/*DATA*/", html)
            self.assertNotIn("fetch(", html)
            self.assertIn("default-src 'none'", html)
            other = self.root / (axis + "-check")
            with redirect_stdout(io.StringIO()):
                main(["edges", str(volume), str(mesh), str(other), "--axis", axis,
                      "--origin", "5", "6", "7", "--no-review"])
            self.assertFalse((other / "review.html").exists())
            check, _, _ = read_tifxyz(other / "sheet_001.tifxyz")
            np.testing.assert_allclose(check, xyz, atol=1e-5)
            with self.assertRaises(FileExistsError):
                solve(read_volume(volume), job, out)

    def test_picker(self):
        x = np.ones((12, 10, 11), dtype=np.uint8)
        html = self.root / "pick.html"
        pick_page(x, 1, 11, "x", (100, 200, 300), html)
        text = html.read_text(encoding="utf8")
        self.assertNotIn("/*DATA*/", text)
        self.assertIn("anchors.json", text)
        self.assertNotIn("http://", text)

    def test_errors(self):
        ct = np.ones((10, 11, 9))
        for z in ((1, 10), (1, 2), (7, 1), (0, 9)):
            with self.assertRaises(ValueError):
                layout(ct, "x", z, [0, 0, 0])
        with self.assertRaises(ValueError):
            parse_job(ct, {"z": [1, 9], "axis": "x", "sheets": [{
                "name": "bad", "front": [[0, 1], [11, 12]], "back": [[0, 1], [8, 5]]}]})

# Trace a local region

## 1. Run the example

Use Python 3.11 in a fresh environment and run the commands from the repository root. A normal CPU is sufficient. The first call compiles several small Numba kernels, so allow extra time and a writable cache.

```sh
python -m pip install .
python -m twoslices demo outputs/demo
```

Open `outputs/demo/review.html` locally. No server is required. Click a position in the surface relief to move the XY and longitudinal cuts. Switch sheets and choose **Inspect largest disagreement**. The faint sheet has a bright neighbor. Its shallow central patch is where an isolated path is most likely to stray.

The demonstration has two known synthetic surfaces. The command prints mean absolute depth error in voxels against both. The files `scan.npy` and `anchors.json` are ready for another run.

```sh
python -m twoslices trace outputs/demo/scan.npy outputs/demo/anchors.json outputs/repeat
```

Each solve needs a fresh output directory. Create the parent folder before writing a standalone marking page.

## 2. Pick two curves on your crop

Start with a local volume, ideally a few hundred voxels per dimension. The solver and self-contained review page use memory proportional to slab size. A full scroll must be cropped first. Both input files and coordinate grids must refer to the same voxel scale. Use approximately isotropic data with visibly brighter papyrus in a darker background.

- `.npy` is a three-dimensional scalar array indexed `[Z,Y,X]`.
- Attached NRRD accepts unsigned 8 or 16 bit, raw or gzip, up to 64 million voxels. The default byte order of axes is X fastest. For the particular harmonized Scroll 1 instance archive use `--scroll1` on **both** pick and trace to read Z fastest. World-space metadata and spacing are ignored.
- `--origin Z Y X` is the global scan coordinate of local voxel [0,0,0]. Local `--z FIRST LAST` includes the two selected sections. They must enclose at least one interior section. The first global Z must be positive for tifxyz.

With the synthetic scan, open `outputs/demo/mark.html` or make a new copy.

```sh
python -m twoslices pick outputs/demo/scan.npy outputs/place.html --z 8 144 --axis x --origin 1000 2000 3000
```

Choose the chart that gives one depth for each transverse column.

| Appearance in XY | Option | Position stored for each point | Longitudinal cut |
| --- | --- | --- | --- |
| Mostly vertical sheet | `--axis x` | [Y, X] | XZ |
| Mostly horizontal sheet | `--axis y` | [X, Y] | YZ |

1. Identify the same sheet in both panels. Mark at least two points per side. In the demo use the second bright band from the left for the faint sheet.
2. Trace the center of the material with more points near bends. Only the shared span is bridged. Points are sorted in the transverse direction. Use **Undo point** to fix a misplaced point.
3. Use **Add sheet** to include another layer in the same chart. Keep the order consistent on both ends. Use **Preview the local input file** to check the coordinates.
4. Save `anchors.json` before reloading. Use its actual path as the second argument after the scan in `trace`. The out directory is the last argument.

For example, with the saved markings in `outputs/my-anchors.json`, run

```sh
python -m twoslices trace outputs/demo/scan.npy outputs/my-anchors.json outputs/mine
```

A minimal input illustrates the coordinate convention. Each stroke uses five points to mark a small patch.

```json
{
  "axis": "x",
  "origin_zyx": [1000, 2000, 3000],
  "z": [8, 144],
  "sheets": [
    {
      "name": "Sheet 1",
      "front": [[6, 45], [29, 55], [59, 53], [92, 66], [127, 58]],
      "back": [[6, 44], [30, 41], [59, 51], [93, 44], [127, 50]]
    }
  ]
}
```

## 3. Inspect the output

| File | Contents |
| --- | --- |
| `trace.json` | Original job, global origin of the first traced row, dimensions, review counts and maximum shifts |
| `sheet_001.tifxyz/` | Full-resolution global `x.tif`, `y.tif`, `z.tif` grids and `meta.json`. Each sample is float32. Scale is [1, 1] |
| `sheet_001_disagreement.npy` | Per-vertex review shifts in voxels. Rows increase in Z and columns increase across the local span |
| `review.html` | Linked CT sections and a mesh-aligned texture view. The page embeds the CT slab and may be large. Use `--no-review` to skip it |

The mint proposal should stay in the selected band throughout the cut. The dashed amber path shows the independent estimate. Click **Mark shifts ≥ 4 vx** to highlight regions that changed noticeably. A small shift does not establish correctness. Inspect both ends, the most crowded part of the gap and any segment following a crop boundary. A good patch should track the same layer in consecutive sections.

Keep both pages private when testing restricted data. The marking page embeds the boundary sections. The review page embeds all sections in the slab. None of the commands uploads results.

## 4. Reuse mesh edges or call Python

For a [tifxyz grid](https://github.com/ScrollPrize/villa/blob/54e1f07ad8097953035351f4b1db834ee1d59c99/lasagna/tifxyz_format.md), each of the first and last rows must be a valid curve on its own integer Z plane. The reader honors an optional validity mask. The edge command uses only those two rows and produces a fresh dense chart. It does not preserve the input parameterization or patch an arbitrary hole.

```sh
python -m twoslices edges outputs/demo/scan.npy outputs/demo/sheet_001.tifxyz outputs/from-edges --axis x --origin 1000 2000 3000
```

```python
import json
from pathlib import Path
import numpy as np
from twoslices import bridge
from twoslices.inputs import parse_job
from twoslices.storage import write_tifxyz

root = Path("outputs/demo")
ct = np.load(root / "scan.npy", allow_pickle=False)
job = json.loads((root / "anchors.json").read_text(encoding="utf8"))
slab, origin, curves = parse_job(ct, job)
first, second = bridge(slab, curves, min_spacing=7.0)
xyz = first.xyz(job["axis"], origin)
write_tifxyz("outputs/from-python.tifxyz", xyz)
```

For custom arrays, `bridge` accepts intensities in `[section, transverse, depth]` order and a list of `Anchors(name, start, front, back)`. The last two arguments are depth arrays with one value per integer transverse position. Use `Anchors.from_knots(name, front, back)` for sparse pairs. `parse_job` performs the axis swap, crops both ends and adds the starting section index to the global origin. Apply the origin only once.

## Limits

The tool assumes a single-valued surface and known correspondence. A real fold may leave the chart. Use a smaller crop, another axis or nearer endpoints. If curves cross, check the names and depth direction before splitting the job. A steep branch can follow the border while the true layer is absent. The tool proposes a dense grid even there. The output follows the material of the sheet. Identifying a particular writing face and interpreting ink are separate tasks.

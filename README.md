# Two Slices

**Mark a papyrus sheet on two CT sections. Trace the surface in between.**

Two Slices is a CPU tool for repairing open strips in a scroll. At a faint spot, a path can leave one winding and follow a brighter neighbor. The tracer lets nearby columns share the costs of *alternative* routes before committing to a path. When several sheets overlap it keeps them in the order marked at the ends.

[Try it](#try-it) · [Operator guide](GUIDE.md) · [中文入门](README.zh-CN.md) · [Algorithm](METHOD.md) · [All results and failures](evidence/README.md) · [Reproduce](bench/README.md)

![A single 367-column surface crossing two adjacent Scroll 1 cubes, with CT texture, XY intersections and all matched labels](evidence/example/joined.png)

*Worked example from two development cubes of PHerc. Paris 4. The same sheet spans the block boundary. The top row shows local CT structure along the three meshes. In the middle row, amber follows the proposed surface and cyan outlines the target material. [Coordinates and seam check](evidence/example/joined.json).*

## Test on Scroll 1

We reserved 31 cubes from the public EduceLab-Scrolls harmonized instance archive. The two boundary sections produced **181 eligible strips in 28 cubes**. Three cubes had no eligible pair of strokes. The method receives CT and two sparse curves per sheet. It sees no interior labels. Every strip was scored.

| Dense grid, mean over cubes | Hit target ↑ | Wrong sheet ↓ | Sustained wrong track ↓ |
| --- | ---: | ---: | ---: |
| Independent paths | 93.452% | 0.893% | 4.606% |
| Same fit and separation, no transport | 94.079% | 0.400% | 2.472% |
| **Two Slices** | **95.192%** | **0.245%** | **1.584%** |

A supported ray has at least one voxel of the target material. The first two rates use such rays. The last counts columns that spent six or more consecutive supported sections on the same wrong ID. Wrong-sheet rates fell in **22 cubes**, stayed equal in two and rose in four compared with independent paths.

On a separate matched grid of all vertices, Two Slices hit **92.182%** of target labels versus **87.188%** for [RectoBridge trace](https://github.com/SuperSourApple/recto-bridge/tree/4119cb0a983d4cd775e274ac1528485af1898709). RectoBridge trace landed on a wrong sheet less often, **0.212%** versus **0.331%**. This comparison uses an open strip with two ends and an extra exterior collar for RectoBridge. Its typical enclosed-hole use case needs a separate evaluation.

![Every test cube with eligible strips, including regressions](evidence/test/cubes.png)

[Biggest improvement](evidence/test/largest-decrease.png) · [Middle case](evidence/test/middle.png) · [Biggest regression](evidence/test/largest-increase.png) · [Case favoring RectoBridge](evidence/test/external-shortfall.png) · [Counts](evidence/test.csv)

## Try it

From a checkout with Python 3.11 or newer, run

```sh
python -m pip install .
python -m twoslices demo outputs/demo
```

Open `outputs/demo/review.html` and click the relief map to move both CT cuts. Switch between the faint sheet and its bright neighbor. To draw your own two strokes, open `outputs/demo/mark.html`. The synthetic example needs no scan download, credentials, GPU or trained weights. The first solve compiles local CPU kernels.

```sh
python -m twoslices trace outputs/demo/scan.npy outputs/demo/anchors.json outputs/repeat
```

The output includes a [tifxyz grid](https://github.com/ScrollPrize/villa/blob/54e1f07ad8097953035351f4b1db834ee1d59c99/lasagna/tifxyz_format.md) per sheet, vertex disagreement in voxels and a standalone review page. Each solve writes to a new directory. The offline HTML embeds image data from the crop. Keep private scans private.

For a real crop, use the [marking and export guide](GUIDE.md). For a public two-block walkthrough, follow [these commands](bench/README.md#try-a-surface-across-a-cube-boundary).

## What to inspect

The two strokes must belong to the same sheet. Depth must be single-valued along either X or Y in each chart. Check the CT near folds and crop edges, even in unflagged areas. The mesh follows material inside a sheet. Choosing a writing face, unrolling the whole scroll and detecting ink remain separate problems. All test data came from one scroll.

The [method](METHOD.md), [protocol](bench/PROTOCOL.md) and [reproduction notes](bench/README.md) describe assumptions and checks. Run `python bench/check.py` to recompute the published rates from counts with only the Python standard library. Run `python -m unittest discover -s tests -v` for the test suite.

## Credit and reuse

The project owner authorized this independent study. OpenAI Codex developed and implemented the method, ran the experiments and prepared the documentation and figures. It has not had independent human validation. Format checks cover exported coordinates and readback. Desktop VC3D integration is untested.

The original code and synthetic example use [MIT](LICENSE). The real-data figures and tables use [CC BY-NC 4.0](DATA.md). They derive from [EduceLab-Scrolls](https://doi.org/10.48550/arXiv.2304.02084) by EduceLab / The University of Kentucky and Vesuvius Challenge annotations. [Data attribution and modifications](DATA.md).

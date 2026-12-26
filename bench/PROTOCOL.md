# Scroll 1 experiment

This study evaluates local surface reconstruction on the **harmonized instance cubes**. Each instance marks material inside a papyrus sheet. A hit says nothing about which face or ply the point lies on.

## Scope and partition

Use the 80 cube pairs in [instance-labels-harmonized.zip](https://dl.ash2txt.org/full-scrolls/Scroll1/PHercParis4.volpkg/volumetric-instance-labels/instance-labels-harmonized.zip) from PHerc. Paris 4. The locally computed SHA-256 is `729e4f54f637b8930b28c9c8c7673969c66160dceeb52dafafe6d5355f161b8a`. The split was chosen by location before inspecting prediction performance. The first coordinate of the directory name is Z.

| Use | Start Z | Cubes |
| --- | --- | ---: |
| Development and parameter choices | ≥ 10000 | 41 |
| Additional development on steep folds | 7000 to 9999 | 8 |
| Final evaluation | < 7000 | 31 |

The eight blocks marked `val` were used to inspect errors and choose the treatment of steep folds. They were scored in three whole-set passes, first with a low-slope solver, then in an angular parameter study and finally with the chosen solver. During development we also tried a rotated coordinate frame on five strips, tested several motion costs on small groups, compared six switching thresholds on cached estimates and explored both masking uncertain cells and smoothing the resulting depths. The additional depth smoothing lowered target hits and was left out. The released method scores all cells. Treat all eight blocks as development evidence. Only `test` was set aside for final assessment.

All three sets come from the **same scroll**. Spatial separation reduces overlap. Nearby cubes, labels and rays are correlated. There is no claim of transfer to another scroll or scan resolution.

For these particular NRRDs the first stored dimension varies along Z. Reshape the attached bytes in C order and transpose axes 2, 1, 0 to obtain ZYX. On one Z, 22 Y and 26 X neighboring face pairs in development, the median intensity correlations were 0.973, 0.981 and 0.969 respectively with this convention. Inferring axis order from a 256³ shape would be ambiguous. See the [archive reader](data.py).

## Simulating an operator

Use local XY sections 32 and 224. Only the two boundary masks define eligibility. A shared positive instance ID represents two strokes on the same sheet. The task assumes that correspondence is known. An automatic system would also have to solve the correspondence problem.

For each ID try the X-depth and Y-depth charts independently.

1. On each endpoint ray take the center of the widest contiguous run of that ID of length at least two. Ignore rays with a combined span over 36 voxels. Multiple distant branches are poor anchors.
2. Find the longest common interval. Break when successive usable transverse coordinates differ by more than seven, or when either depth changes by more than 7 plus 1.75 times the transverse distance. Require at least 64 columns of span.
3. Keep the wider chart for the ID. X depth wins ties. Sample knots at the nearest eligible column to every eighth column, and include the last eligible column. Interpolate the two curves linearly.
4. Attempt every resulting strip. Trace strips in the same axis together. When input curves cross, the benchmark scores all strips in that chart individually and reports the fallback. The interactive tool raises an error so the operator can correct the crossing.

No label, height, CT response or accuracy inside the gap is used to select strips. The solver receives intensities, coordinates and names. Changing the names does not affect its decisions. Read [anchors.py](anchors.py) and [run.py](run.py).

## Controls on the full grid

All methods receive the same curves and interval. Each tracing method sees the same intensity slab. Use the wide, angular metric for a strip when the median absolute boundary displacement is at least a quarter of the Z span or any displacement exceeds twice that span. Keep the slope fit only for the other strips. This decision applies equally to independent and coupled solves. The controls use identical resampling, recentering and motion costs where applicable. The interior has 191 sections (33 through 223). The endpoints never count. Every position has a prediction. The review flag cannot exclude a miss.

| Key | Recipe |
| --- | --- |
| `linear` | Interpolate in Z between the two strokes |
| `independent` | Solve an axial minimum-cost path separately in each sampled column, interpolate and recenter |
| `independent_ordered` | Project the independent result onto the same separation constraints |
| `no_transport` | Independent paths with the same optional slope fit, recentering and order projection as the full method. This isolates the contribution of transport |
| `transport` | Transport the excess costs of alternative routes across the sheet, retrace, optionally fit and recenter, before the order projection |
| `two_slices` | Complete method |

Round the predicted depth to the nearest voxel. A **supported ray** contains the requested instance at one or more depths. On these rays distinguish a hit on that ID, a point on a different positive ID, and label zero (background or unmarked material). All three enter the denominator. A ray with no target cannot yield a correct depth on this chart. Also report hits and wrong IDs over **all** interior cells. Report an empty or unsupported case explicitly.

A **sustained wrong track** is a transverse column with six or more successive interior voxels along Z on the same wrong positive ID, each on a supported ray. Divide by the number of columns. This guards against a few isolated labeling errors. It does not count jumps that end in background or return within six slices.

Order checks are independent of label scoring. At each transverse coordinate, sort overlapping same-chart traces by the front depths. Count adjacent pairs at each hidden section whose signed spacing is nonpositive or below one voxel. There is no inter-chart constraint.

## Comparison with an external solver

Use unmodified [RectoBridge](https://github.com/SuperSourApple/recto-bridge/tree/4119cb0a983d4cd775e274ac1528485af1898709) by SuperSourApple (MIT) with its default and trace modes. The adapter is in [other.py](other.py). Both methods receive the same span and interpolated edge curves. RectoBridge requires a two-dimensional trusted band, so it also receives the available dense center positions on **two extra planes outside the gap**, Z 30 and 226. Two Slices gets no such planes. The two independent upstream solves each receive one sheet. Two Slices can use other eligible sheets for final separation. The row immediately before separation is reported separately.

Use an unrotated 2-voxel chart for the input grid, taking every other column starting at the left edge and even Z within the gap. Convert 16-bit scans to the high byte for this upstream API unless already within byte range. Replicate the outermost CT sample wherever its requested halo exceeds the available cube. The other method uses the original intensity range after robust normalization. The source cannot supply real contact information beyond a cube boundary.

On this common index grid, look up **each solver's actual XYZ** rounded to integer coordinates. This lets the external solver move tangentially. Use all points, including background, in the denominator. An out-of-cube point counts as a miss and is listed separately. Exclude any failed external solve from both sides of this secondary panel and list it. Retain that case in the main panel. Report only `hit_all`, `wrong_all` and `outside` for comparing solvers in this panel. Its sampled columns can shift in space and differ in physical step size. The comparison does not cover VC3D GrowPatch, finished human meshes or the entire Vesuvius pipeline.

## Reporting

Take the mean of the per-strip percentages in each cube, then the mean over cubes with cases. Count every eligible cube once. Summarize absolute counts alongside the percentages. Resample whole cubes with replacement 10,000 times using NumPy seed 241226 on paired differences. The 2.5th and 97.5th percentiles describe sensitivity to the mix of cubes. They do not quantify uncertainty across independent scrolls.

The main question is whether coupling and separation reduce wrong-sheet occupancy and sustained errors relative to the independent paths while retaining or improving target hits across multiple real regions. The external solver is a further comparison on its own grid. Report mixed results and the worst cases. Do not select a method or tune parameters using final test performance.

For the figures sort all supported strips by the full-grid decrease in wrong-sheet rate versus the independent control, then cube name and ID. Show the two extremes, the lower median and the smallest paired hit-rate difference versus RectoBridge trace. In each image, select the XY section with the largest absolute change versus independent paths in the five-row running mean of hit fraction minus wrong fraction on the matched grid. Use the middle section if the two profiles agree. See [views.py](views.py). Cases and illustrated sections give context to the aggregate measurements. Include every scored strip and report the number of cubes in which each metric rose or fell. For review cues, count positions where the maximum of the transport and projection changes reaches four voxels. Report the fraction of all positions flagged and how many wrong IDs the flag covers. No score is gated on this flag.

Data used in the preparation of this article were obtained from the EduceLab-Scrolls dataset. Copyright EduceLab / University of Kentucky. Instance labels distributed by the Vesuvius Challenge. See [data and image credits](../DATA.md).

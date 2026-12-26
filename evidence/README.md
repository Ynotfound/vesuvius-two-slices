# Where the surface stays on the sheet

Two Slices bridges two **known corresponding strokes** through a 192-voxel interval in Scroll 1. We used manual instance masks at the ends to simulate the strokes. The predictions in the middle used CT intensities. Instance membership measures whether a vertex lies in the desired sheet of papyrus. A correct point may still lie on the wrong face for reading.

[Experimental design](../bench/PROTOCOL.md) · [Commands](../bench/README.md) · [Score file](test.csv) · [Summary with paired intervals](test.json) · [Data attribution](../DATA.md)

## Test split

We reserved the 31 cubes starting below Z 7000 before measuring accuracy. In 28 cubes the paired sections yielded 181 eligible strips, with 5,822 total input knots across both ends. Three cubes had no eligible strip (`00000_02408_04560`, `01024_02152_04048`, `01024_02152_04304`). All 181 strips had reference support inside the gap. No chart had to fall back to separate solves. Every strip had both external results.

There were **4,088,737** predicted cells between the strokes, including 3,948,987 rays containing the target ID somewhere along the depth axis. No outcome depends on an acceptance threshold. The two endpoints are excluded. Each percentage below is a mean of strip rates within cubes, then a mean over cubes. Nearby cubes share structure and the study covers one scroll only.

### Dense grid

The first two columns count points on rays where the target is present. A sustained error means a column spent at least six consecutive supported slices on one wrong ID. The last two percentages include all interior cells, even where no depth could hit the label. A lower value is better for wrong IDs and sustained tracks.

| Method | Hit | Wrong ID | Sustained | Hit, all | Wrong ID, all |
| --- | ---: | ---: | ---: | ---: | ---: |
| Straight interpolation | 49.434% | 3.022% | 14.436% | 47.968% | 3.079% |
| Independent paths | 93.452% | 0.893% | 4.606% | 90.566% | 1.006% |
| Independent + separation | 93.378% | 0.745% | 4.058% | 90.494% | 0.831% |
| No transport | 94.079% | 0.400% | 2.472% | 91.144% | 0.476% |
| Transport before separation | 95.198% | 0.291% | 1.944% | 92.225% | 0.375% |
| **Two Slices** | 95.192% | 0.245% | 1.584% | 92.220% | 0.325% |

Across all supported vertices, independent paths placed 33,316 points on another labeled sheet. Two Slices placed 10,195 there and hit the target at 3,756,634 points. The remaining 182,158 points fell on background or unlabeled material. Of 21,407 transverse columns, 973 had a sustained error with independent paths and 374 with Two Slices. These totals give every vertex or column one vote, so their ratios differ slightly from the cube means.

The closest ablation, **No transport**, retains the same optional slope fit and separation. Adding the lateral step raised hit rate and reduced wrong-sheet occupancy. The final separation step traded a small amount of hit rate for fewer wrong IDs. Of 2,554,052 adjacent same-chart comparisons, the independent solution had 573 nonpositive spacings and 3,451 spacings below one voxel. Just before the final projection 13 were below one voxel. After projection none were. This constraint says nothing about two different chart directions.

![Hit-rate, wrong-ID and sustained-track changes in every test cube with eligible strokes](test/cubes.png)

### Matched external comparison

[RectoBridge](https://github.com/SuperSourApple/recto-bridge/tree/4119cb0a983d4cd775e274ac1528485af1898709) solves a related mesh-repair problem. Here the strip has no trusted side rim. Both solvers receive the same interpolated ends. We provide RectoBridge 21,134 additional available collar samples from two exterior planes. Two Slices can use adjacent sheets to maintain order. The pre-separation result shows the contribution of that step.

The shared grid has 1,021,345 index positions at two-voxel spacing. Each lookup follows the actual XYZ vertex of the respective solver. The external methods are free to move tangentially, including out of the available cube. An outside point is a miss and is included in the denominator. A wrong ID requires landing on another positive label inside the cube.

| Method | Target hit | Wrong ID | Outside |
| --- | ---: | ---: | ---: |
| Straight interpolation | 47.667% | 3.108% | 0.000% |
| Independent paths | 90.549% | 1.013% | 0.000% |
| Independent + separation | 90.477% | 0.834% | 0.000% |
| No transport | 91.103% | 0.480% | 0.000% |
| Transport before separation | 92.187% | 0.382% | 0.000% |
| **Two Slices** | 92.182% | 0.331% | 0.000% |
| RectoBridge | 85.101% | 0.192% | 1.990% |
| RectoBridge trace | 87.188% | 0.212% | 1.811% |

**The tradeoff matters.** Two Slices hit more target material than RectoBridge trace in all 28 cube averages. It landed on other labeled sheets more often in 19 of them. Both external modes had fewer wrong IDs on average. Operators prioritizing the avoidance of every wrong-sheet contact should take this limitation seriously. These numbers describe an open-strip task. They do not estimate performance in enclosed holes with a trustworthy surrounding rim.

### Paired changes

Each entry is Two Slices minus the named comparator in percentage points. The brackets cover the 2.5th and 97.5th percentiles of 10,000 paired resamples of the cubes. The last column counts raw metric directions, so **down is favorable for wrong and sustained**. The intervals measure sensitivity to the selection of cubes in this single scroll.

| Comparator | Metric | Difference [resample range] | Up / same / down |
| --- | --- | ---: | ---: |
| Independent paths | hit | +1.740 [+1.158, +2.360] | 26 / 0 / 2 |
| Independent paths | wrong | -0.648 [-0.959, -0.367] | 4 / 2 / 22 |
| Independent paths | sustained | -3.022 [-4.223, -1.897] | 1 / 4 / 23 |
| Independent + separation | wrong | -0.500 [-0.727, -0.295] | 4 / 2 / 22 |
| No transport | wrong | -0.156 [-0.311, -0.052] | 6 / 3 / 19 |
| Transport before separation | wrong | -0.047 [-0.103, -0.008] | 0 / 19 / 9 |
| RectoBridge trace | hit (all) | +4.994 [+4.183, +5.875] | 28 / 0 / 0 |
| RectoBridge trace | wrong (all) | +0.119 [+0.010, +0.251] | 19 / 4 / 5 |

### What the operator sees

The review page marks positions where the transport and order comparison changes depth by at least four voxels. It marked 131,036 of 4,088,737 interior positions (3.20%). These contained 1,600 of 15,467 points on a different ID when counting all rays (10.34%). Most wrong IDs were outside the highlight. Inspect the entire strip before accepting a mesh.

## Cases selected by the written rule

Selection uses the full grid for the first three images. The percentages **inside** each image use the coarser grid and all vertices so the external solver can be shown on equal footing. The top panels show contrast-enhanced CT sampled on the mesh. The middle panels use one shared XY section per comparison. The bottom maps account for every vertex. See [figure selection](../bench/views.py).

### Largest decrease · 01744_02256_03792 · 241

Supported wrong ID fell from 13.23% to 1.10%. There are many unsupported rays on this strip. The coarser all-vertex panel includes those misses.

![Region with the largest reduction](test/largest-decrease.png)

### Middle case · 02000_02512_02256 · 253

Both methods stayed off neighboring IDs on the supported grid. Two Slices hit 15,864 of 16,362 supported rays here, up from 15,682. A zero change in wrong IDs is common at strip level.

![Middle strip by wrong-ID change](test/middle.png)

### Largest increase · 01744_02512_04560 · 171

Supported wrong ID rose from 5.15% to 6.24%. Target hits also rose. The background count fell. A higher hit rate can coexist with a worse wrong-sheet problem.

![Region where sharing the path was detrimental](test/largest-increase.png)

### Largest hit deficit against RectoBridge trace · 02000_02256_02256 · 256

On this strip RectoBridge trace hit 4,054 of 5,605 common grid positions. Two Slices hit 3,519. This is a case to inspect and re-mark before use.

![Test strip favoring the external method](test/external-shortfall.png)

## Development results

We selected parameters on 41 development cubes and 8 more cubes used to study severe bends. Numbers from these two groups have **no weight in the test summary**.

| Split | Cubes | Strips | Hit, independent | Hit, Two Slices | Wrong ID, independent | Wrong ID, Two Slices |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [Development](dev.csv) | 41 | 188 | 91.972% | 94.122% | 1.379% | 0.361% |
| [Steep-fold study](val.csv) | 8 | 43 | 94.637% | 96.759% | 1.203% | 0.359% |

For every comparator, [development summary](dev.json) and [steep-fold summary](val.json) give both the dense and matched panels.

### Two neighboring blocks, one mesh

The [worked example](../bench/README.md#try-a-surface-across-a-cube-boundary) traces sheet 37 over 367 transverse positions in two adjacent development blocks. All 70,831 tifxyz vertices matched a fresh solve after export. Over the 16 columns straddling the join, Two Slices hit 3,056 of 3,056 interior positions. The largest predicted depth step across the join was 0.49 voxel. Over the entire supported interior it hit 68,765 of 69,944 points, with two points on other IDs. [Counts and seam check](example/joined.json).

![Same sheet spanning a boundary between two development cubes](example/joined.png)

Data and derived illustrations use EduceLab-Scrolls (EduceLab / The University of Kentucky) and Vesuvius Challenge annotations. [CC BY-NC 4.0 and transformation details](../DATA.md).

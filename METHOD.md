# How the bridge works

A dark stretch between two bright papyrus fibers can make the shortest path jump to the next winding. Stronger smoothing after the jump can turn the mistake into a very convincing surface. Two Slices keeps the costs of alternative paths available until adjacent columns have had a chance to weigh in.

## Domain

Write a candidate as a single depth `d(z,u)`. With X as depth, `u` is Y. With Y as depth, `u` is X. Z and `u` are integer indices in the output. Each supplied curve pair is interpolated over the transverse interval shared by both strokes. Working coordinates are local voxels with unit spacing. The tool assumes the operator has identified the same sheet twice.

Several sheets may share a slab. They can start and stop at different values of `u`. A pair must have a consistent order wherever their input strokes overlap. Intersection in a projection onto a different chart is outside this guarantee. A true overhang can require more than one depth at the same `(z,u)`. Split the region or change chart before tracing it.

## 1. Measure local orientation

[core.py](twoslices/core.py) scales the CT to its sampled 1st and 99th percentiles and clips to [0, 1]. Gaussian smoothing with a 1.45 voxel standard deviation precedes gradient estimation. Computation uses every second Z section and transverse column, always including the last one, and every integer depth.

For either direction `i` in {Z, U}, let `g` be the smoothed image and `B` two successive 3 × 5 × 5 box filters. Write

```text
D = B(g_d²) + regularizer
M = -B(g_i g_d)
E = B(g_i²)
ordinary slope = M / D
```

The regularizer is 5% of the mean depth energy, floored at 1e-9. The ordinary branch clips slopes to ±1.8. A shallow depth derivative makes this estimate unreliable around steep bends.

The pair of strokes alone selects the steep branch. Use it when the median absolute change of depth between endpoints reaches 0.25 times the Z span, or the largest change exceeds twice that span. In each 2D tensor blend the ordinary estimate with the principal-axis slope

```text
angular slope = tan(0.5 atan2(2M, D-E))
anisotropy = sqrt((D-E)² + 4M²) / (D+E)
angular weight = 0.94 min(1, 1.4 anisotropy)
```

Clip the angular slope and the blend to ±8. Use both the axial and transverse estimates in the selected branch. The image term is `-0.20 (g - 0.75 G7(g))` where `G7` smooths only along depth. This favors locally bright material.

## 2. Find the price of every alternative

In [_paths.py](twoslices/_paths.py) forward and reverse dynamic programs respect the rounded pinned depths at the ends. For a move of `v` voxels over a signed step `h`, with measured slopes `a` and `b` at its two endpoints, the ordinary transition penalty is

```text
(v - h (a+b)/2)²,   |v| ≤ 2 |h|
```

The steep branch measures the perpendicular offset at each end and discounts long steps. A small length cost discourages detours.

```text
e(a) = (v - h a)² / (1 + a²)
penalty = (e(a) + e(b)) / (2 sqrt(1 + (v/h)²)) + 0.001 v²
|v| ≤ 8 |h|
```

For a stationary step on the first or last depth voxel only, cap this steep penalty at 0.05. A trace can stay on the edge while material leaves the field of view. Such a point is still scored and needs human inspection.

At each sampled site, add the forward and reverse costs, subtract the double-counted image term and subtract the minimum along depth. The resulting **min-marginal** is the extra cost of the best complete path forced through a given depth. A small value at two very different depths means either route is plausible for this column.

## 3. Transfer evidence before choosing a surface

Sweep across columns in each direction. At depth `k`, transport into the previous column by stepping sideways along the measured transverse tilt. Clamp the inferred depth to the available interval and sample by linear interpolation. Each sweep begins with zero at its boundary. For the previous column `p` and present column `u`, the update is

```text
location = k + (p-u) * tilt(z,u,k)
carried(u,k) = 0.93 * sample(carried(p), location)
             + 0.07 * sample(min(excess(p), 16), location)
```

Add 0.36 times the sum of both messages to the original image costs. Solve the axial paths once more. The cap limits the effect of a neighbor with no plausible alternative. The two passes send evidence from other columns. They do not copy the winning depth. The dynamic programs are exact for their individual cost arrays. The lateral update is a heuristic for coupling the array of paths.

## 4. Restore subvoxel depth

Interpolate to the dense chart and reinstate the original strokes. On ordinary strips only, [_shape.py](twoslices/_shape.py) fits first differences to re-sampled tilt estimates while tethering the result to the proposed surface. A sine transform along Z fixes the ends. A cosine transform across columns leaves the sides free. Four damped iterations limit any one update to five voxels.

For either branch, sample 21 CT values around each position in a bent stack following the surface. Smooth these profiles locally and average depth offsets under a soft brightness maximum with a quadratic penalty for distance. Restore the exact fractional strokes after recentering.

## 5. Keep distinct sheets apart

[order.py](twoslices/order.py) operates at each shared column. Adjacent gaps must reach the smallest of seven voxels (configurable) and both endpoint separations. Subtract cumulative gaps, solve bounded least-squares isotonic regression by pooling adjacent violators and add the offsets back. This is an exact projection for the supplied ordered depths and minimum gaps. It preserves the outer curves. An isolated sheet sees no change.

## Review cues

At each vertex, take the larger of two absolute depth changes. One compares the no-transport control after ordering to the transported surface before ordering. The other measures the final projection step. The viewer can highlight values of four voxels or more. This is a disagreement cue. It has no probability interpretation, and two solvers can agree on the wrong layer. Inspect the unmodified CT, especially at thick folds, edges and regions with little contrast.

The fixed parameters above were chosen on the development and steep-fold subsets of Scroll 1. See the [evaluation protocol](bench/PROTOCOL.md) for the comparison and its limits.

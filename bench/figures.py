"""Render matched CT comparisons and a per-cube overview from saved results."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.collections import LineCollection
from matplotlib.patches import Rectangle
import numpy as np

from twoslices.texture import relief_zyx, to_byte
from .data import Archive
from .summary import read, cube_rates
from .views import choose, grids, classes, section, densify, intersect

INK, GRAY, PAPER = "#152736", "#455e72", "#f7f8f4"
TEAL, RED, GOLD = "#00695e", "#b73e2f", "#ffb52c"
PALETTE = ("#25243b", "#e6dfd4", "#cb432d", "#228578")
TITLES = {"independent": "Independent paths", "rectobridge_trace": "RectoBridge · trace",
          "two_slices": "Two Slices"}
HEADINGS = {"largest-decrease": "Largest decrease in wrong-sheet rate",
            "middle": "Middle change in wrong-sheet rate",
            "largest-increase": "Largest increase in wrong-sheet rate",
            "external-shortfall": "Lowest hit-rate difference vs. RectoBridge trace"}
CREDIT = "PHerc. Paris 4    /    EduceLab-Scrolls © EduceLab, University of Kentucky    /    Vesuvius Challenge annotations    /    CC BY-NC 4.0"


def label(fig, x, y, s, size=10, color=INK, weight="normal", align="left", **kw):
    fig.text(x, y, s, color=color, fontsize=size, weight=weight, va="center", ha=align, **kw)


def viewport(edges, shape):
    valid = [a.reshape(-1, 2) for a in edges if a.size]
    if not valid:
        return 0, shape[1] - 1, 0, shape[0] - 1
    points = np.concatenate(valid)
    xmax, ymax = np.array(shape[::-1]) - 1
    x, y = np.clip(points, [0, 0], [xmax, ymax]).T
    width = max(100, np.ptp(x) + 40, 1.25 * (np.ptp(y) + 40))
    height = min(ymax, width / 1.25)
    width = min(width, xmax)
    x0 = np.clip((x.min() + x.max() - width) / 2, 0, xmax - width)
    y0 = np.clip((y.min() + y.max() - height) / 2, 0, ymax - height)
    return x0, x0 + width, y0, y0 + height


def panel(fig, left, top, width, height):
    ax = fig.add_axes([left, top-height, width, height])
    ax.set_axis_off()
    return ax


def comparison(item, title, predictions, ct, reference, path, dpi=150):
    target = item.row["label"]
    xyz = grids(predictions, item.row)
    maps = {k: classes(v, reference, target) for k, v in xyz.items()}
    if "paired" in item.row:
        for name, m in maps.items():
            counts = item.row["paired"][name]
            for num, key in [(0, "outside"), (2, "wrong_all"), (3, "hit_all")]:
                if (m == num).sum() != counts[key] or m.size != counts["total"]:
                    raise ValueError(f"Unmatched chart for {item.slug} {name} {key}")
    z = section(maps)
    edges = {k: intersect(v, z) for k, v in xyz.items()}
    image = to_byte(ct[z])
    x0, x1, y0, y1 = viewport(edges.values(), image.shape)
    side = item.row["axis"].upper()
    fig = plt.figure(figsize=(12, 10.6), facecolor=PAPER)
    label(fig, .04, .966, f"SCROLL 1   /   {item.cube}   /   SHEET {target}   /   DEPTH {side}", 10, TEAL, "bold")
    label(fig, .96, .966, "TWO SLICES     /     SURFACE CHECK", 9, GRAY, "bold", "right")
    label(fig, .04, .918, title, 21, INK, "bold")
    label(fig, .04, .878, "Matched grid with two-voxel spacing. Percentages count every vertex, including points outside the cube.", 11, GRAY)
    label(fig, .04, .762, "01    STRUCTURE ALONG THE PROPOSED MESH", 10, TEAL, "bold")
    label(fig, .96, .762, "Local contrast of five CT samples along the normal", 10, GRAY, align="right")
    label(fig, .04, .518, f"02    SAME XY SECTION    /    LOCAL Z {z}", 10, TEAL, "bold")
    label(fig, .96, .518, "Cyan outline = target material     ·     Amber line = mesh intersection", 10, GRAY, align="right")
    label(fig, .04, .245, "03    INSTANCE LOOKUP", 10, TEAL, "bold")
    for x, idx, key in ((.365, 3, "Target"), (.475, 2, "Other sheet"), (.63, 1, "Background / unknown"), (.854, 0, "Outside")):
        fig.add_artist(Rectangle((x, .239), .013, .013, transform=fig.transFigure,
                                 color=PALETTE[idx], linewidth=0))
        label(fig, x+.019, .245, key, 9.5, GRAY)
    width = (.92 - .016 * (len(xyz) - 1)) / len(xyz)
    for i, (key, mesh) in enumerate(xyz.items()):
        left = .04 + (width + .016) * i
        center = left + width / 2
        m = maps[key]
        label(fig, center, .831, TITLES[key], 14, TEAL if key == "two_slices" else INK,
              "bold", "center")
        label(fig, center, .802,
              f"{100 * (m == 3).mean():.2f}% hit     /     {100 * (m == 2).mean():.2f}% other",
              10.5, GRAY, align="center")
        ax = panel(fig, left, .744, width, .2)
        relief = relief_zyx(ct, densify(mesh))
        ax.imshow(relief, cmap="gray", vmin=0, vmax=255, interpolation="bilinear", aspect="equal")
        ax = panel(fig, left, .496, width, .228)
        ax.imshow(image, cmap="gray", vmin=0, vmax=255, interpolation="nearest")
        if (reference[z] == target).any():
            ax.contour(reference[z] == target, levels=[.5], colors=["#46f6ee"], linewidths=.85)
        for color, lw in (("#271b15", 3.1), (GOLD, 1.65)):
            ax.add_collection(LineCollection(edges[key], colors=color, linewidths=lw, capstyle="round"))
        ax.set(xlim=(x0, x1), ylim=(y1, y0))
        ax = panel(fig, left, .226, width, .142)
        ax.imshow(m, vmin=0, vmax=3, cmap=ListedColormap(PALETTE), interpolation="nearest", aspect="auto")
    label(fig, .04, .058, "Maps run from Z 34 to 222 (top to bottom) and span the strip width. XY shows the strongest local change vs. independent paths.", 9.3, GRAY)
    label(fig, .04, .026, CREDIT, 8.5, GRAY)
    fig.savefig(path, dpi=dpi, facecolor=PAPER, metadata={"Software": "Two Slices"})
    plt.close(fig)


def overview(data, path, dpi=150):
    by_cube = cube_rates(data, "full")
    left = by_cube["independent"]
    right = by_cube["two_slices"]
    cubes = sorted(left)
    if not cubes:
        raise ValueError("Empty split")
    n = len(cubes)
    delta = 100 * np.stack([right[k] - left[k] for k in cubes])
    delta[:, 1:3] *= -1
    height = 2.5 + .25*n
    fig = plt.figure(figsize=(12, height), facecolor=PAPER)
    label(fig, .036, 1-.4/height, "Change from independent paths by cube", 20, INK, "bold")
    label(fig, .036, 1-.82/height, "Percentage points, averaging strips within each cube. Positive values favor Two Slices. Each column uses its own scale.", 10.5, GRAY)
    names = ("Higher hit rate", "Lower wrong-sheet rate", "Fewer sustained errors")
    for j in range(3):
        ax = fig.add_axes([.202 + j * .263, .78 / height, .227, .25*n / height])
        ax.set_facecolor(PAPER)
        ax.axvline(0, lw=.9, color=GRAY, zorder=2)
        if j == 0:
            for y, cube in enumerate(cubes):
                ax.text(-.08, y, cube, transform=ax.get_yaxis_transform(), ha="right",
                        va="center", fontsize=9, family="monospace", color=GRAY)
        for y, value in enumerate(delta[:, j]):
            if y % 2 == 0:
                ax.axhspan(y-.5, y+.5, color="#e9eeea", lw=0, zorder=0)
            if np.isfinite(value):
                color = TEAL if value >= 0 else RED
                ax.barh(y, value, height=.55, color=color, zorder=3)
                if abs(value) < .00001:
                    ax.plot(0, y, marker=".", color=GRAY, ms=4, zorder=4)
            else:
                ax.text(.5, y, "n/a", color=GRAY, ha="center")
        low, high = np.nanmin(delta[:, j]), np.nanmax(delta[:, j])
        width = max(high, 0) - min(low, 0) or 1
        ax.set(xlim=(min(low, 0) - .04*width, max(high, 0) + .04*width),
               ylim=(n-.5, -.5), yticks=[])
        ax.set_title(names[j], fontsize=11, color=INK, weight="bold", pad=10)
        ax.tick_params(colors=GRAY, labelsize=9, length=3)
        ax.locator_params(axis="x", nbins=5)
        ax.spines[:].set_visible(False)
    label(fig, .036, .22 / height, CREDIT, 8.5, GRAY)
    fig.savefig(path, dpi=dpi, facecolor=PAPER, metadata={"Software": "Two Slices"})
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results", type=Path, help="Run directory made with --keep-arrays")
    p.add_argument("--archive", required=True, type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--dpi", type=int, default=150)
    args = p.parse_args()
    data = read(args.results)
    cases = choose(data)
    src = Archive(args.archive)
    args.out.mkdir(parents=True, exist_ok=False)
    overview(data, args.out / "cubes.png", args.dpi)
    for name, item in cases.items():
        print(name, item.slug, flush=True)
        with np.load(args.results / "local" / (item.slug + ".npz")) as pred:
            comparison(item, HEADINGS[name], pred, *src.read(item.cube),
                       args.out / (name + ".png"), args.dpi)


if __name__ == "__main__":
    main()

"""Summarize all scored sheets, giving each cube equal weight."""
import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path

import numpy as np

from .data import partition

RATES = (("hit", "visible"), ("wrong", "visible"), ("sustained", "columns"),
         ("hit_all", "total"), ("wrong_all", "total"), ("outside", "total"))


def read(path):
    paths = sorted(Path(path).glob("?????_?????_?????.json"))
    if not paths:
        raise ValueError("No completed cube reports")
    data = [json.loads(p.read_text(encoding="utf8")) for p in paths]
    if len({b["cube"] for b in data}) != len(data):
        raise ValueError("Duplicate cube")
    if len({(partition(b["cube"]), b["archive"], b["external"]) for b in data}) != 1:
        raise ValueError("Do not combine different splits or comparator versions")
    return data


def rows(data):
    for block in data:
        for s in block["strips"]:
            for exp in ("full", "paired"):
                for method, m in s.get(exp, {}).items():
                    yield {"cube": block["cube"], "label": s["label"], "axis": s["axis"],
                           "start": s["start"], "stop": s["stop"], "knots": s["knots"],
                           "panel": exp, "method": method, **m}


def cube_rates(data, panel):
    groups = defaultdict(lambda: defaultdict(list))
    for row in rows(data):
        if row["panel"] == panel:
            groups[row["method"]][row["cube"]].append(row)
    return {
        method: {
            cube: np.array([np.mean([s[k] / s[d] for s in items if s[d]])
                            if any(s[d] for s in items) else np.nan
                            for k, d in RATES])
            for cube, items in cubes.items()}
        for method, cubes in groups.items()}


def paired_delta(proposed, control, metric):
    """Paired resampling shows sensitivity to cube composition within one scroll."""
    if set(proposed) != set(control):
        raise ValueError("Mismatched methods")
    d = np.array([proposed[k][metric] - control[k][metric] for k in sorted(control)])
    d = d[np.isfinite(d)] * 100
    if not len(d):
        return None
    rng = np.random.default_rng(241226)
    boot = rng.choice(d, size=(10000, len(d))).mean(axis=1)
    return {"n": len(d), "up": int((d > 1e-10).sum()), "down": int((d < -1e-10).sum()),
            "delta_pp": float(d.mean()), "resample_pp": np.percentile(boot, [2.5, 97.5]).tolist()}


def summarize(data):
    sheets = [s for b in data for s in b["strips"]]
    full = [s["full"]["two_slices"] for s in sheets]
    summary = {
        "split": partition(data[0]["cube"]), "cubes": len(data), "strips": len(sheets),
        "empty_cubes": [b["cube"] for b in data if not b["strips"]],
        "no_visible": sum(m["visible"] == 0 for m in full),
        "extra_pairs": sum("paired" in s for s in sheets),
        "rejections": {b["cube"]: b["external_errors"] for b in data if b["external_errors"]},
        "separate_fallback": {b["cube"]: b["conflicts"] for b in data if b["conflicts"]},
        "total": sum(m["total"] for m in full),
        "visible": sum(m["visible"] for m in full),
        "flagged": sum(s["risk"]["flagged"] for s in sheets),
        "wrong_flagged": sum(s["risk"]["wrong_flagged"] for s in sheets),
        "wrong_all": sum(m["wrong_all"] for m in full),
    }
    order = defaultdict(lambda: {"pairs": 0, "reversed": 0, "under_one": 0})
    for b in data:
        for rec in b["order"]:
            r = order[rec["method"]]
            for k in r:
                r[k] += rec[k]
    summary["order"] = dict(order)
    for panel in ("full", "paired"):
        groups = cube_rates(data, panel)
        summary[panel] = {}
        for method, by_cube in groups.items():
            rates = np.nanmean(list(by_cube.values()), axis=0) * 100
            comparisons = {}
            if method != "two_slices":
                metrics = [0, 1, 2] if panel == "full" else [3, 4]
                comparisons = {RATES[i][0]: paired_delta(groups["two_slices"], by_cube, i)
                               for i in metrics}
            summary[panel][method] = {
                "cubes": len(by_cube),
                "pct": {k: float(r) if np.isfinite(r) else None for (k, _), r in zip(RATES, rates)},
                "two_slices_minus_this": comparisons,
            }
    return summary


def save_csv(data, path):
    lines = list(rows(data))
    if not lines:
        raise ValueError("No eligible sheets")
    with Path(path).open("x", newline="", encoding="utf8") as out:
        writer = csv.DictWriter(out, fieldnames=list(lines[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument("--csv", type=Path)
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    data = read(args.path)
    stats = summarize(data)
    if args.csv:
        save_csv(data, args.csv)
    if args.json:
        with args.json.open("x", encoding="utf8") as f:
            json.dump(stats, f, indent=2, allow_nan=False)
            f.write("\n")
    print(stats["split"], stats["cubes"], "cubes,", stats["strips"], "strips,",
          stats["extra_pairs"], "external comparisons")
    for panel in ("full", "paired"):
        names = ("hit", "wrong", "sustained") if panel == "full" else ("hit_all", "wrong_all", "outside")
        print(panel, *names)
        for method, item in stats[panel].items():
            print(f"{method:22}", *["--" if item["pct"][k] is None
                                     else f"{item['pct'][k]:7.3f}" for k in names])


if __name__ == "__main__":
    main()

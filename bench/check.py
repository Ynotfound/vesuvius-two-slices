"""Recompute published rates and paired changes with the Python standard library."""
import argparse
from collections import defaultdict
import csv
from hashlib import sha256
import json
from math import isclose
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parent.parent
CONTROL = {"linear", "independent", "independent_ordered", "no_transport", "transport", "two_slices"}
OTHER = {"rectobridge", "rectobridge_trace"}
FIELDS = ("total", "visible", "hit", "wrong", "hit_all", "wrong_all", "outside", "columns", "sustained")
METRICS = {"full": [("hit", "visible"), ("wrong", "visible"), ("sustained", "columns")],
           "paired": [("hit_all", "total"), ("wrong_all", "total"), ("outside", "total")]}


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def manifest():
    lines = (ROOT / "bench/frozen.sha256").read_text(encoding="utf8").splitlines()
    for line in lines:
        expected, name = line.split("  ", 1)
        path = (ROOT / name).resolve()
        require(path.is_relative_to(ROOT), "Unexpected manifest entry")
        content = path.read_bytes().replace(b"\r\n", b"\n")
        require(sha256(content).hexdigest() == expected, f"Changed file {name}")
    print(f"Checked {len(lines)} files in the method and protocol snapshot")


def check_counts(row):
    values = {k: int(row[k]) for k in FIELDS}
    full = row["panel"] == "full"
    require(row["panel"] in METRICS, "Unknown panel")
    require(row["axis"] in ("x", "y") and int(row["label"]) > 0, "Invalid strip")
    length = int(row["stop"]) - int(row["start"])
    require(length >= 64, "Short strip")
    require(min(values.values()) >= 0, "Negative counts")
    require(values["columns"] == (length if full else (length + 1) // 2), "Grid mismatch")
    require(values["total"] == values["columns"] * (191 if full else 95), "Missing cells")
    require(values["sustained"] <= values["columns"], "Invalid run count")
    require(values["hit"] + values["wrong"] <= values["visible"] <= values["total"],
            "Inconsistent support")
    require(values["outside"] + values["hit_all"] + values["wrong_all"] <= values["total"],
            "Invalid cell classification")
    for k in ("hit", "wrong"):
        require(values[k] <= values[k + "_all"], "Support exceeds all points")
    if row["method"] in CONTROL:
        require(values["hit"] == values["hit_all"] and values["outside"] == 0,
                "A fixed-chart prediction left the field or hit an unsupported ray")
    return values


def verify(path):
    stats = json.loads(path.with_suffix(".json").read_text(encoding="utf8"))
    cases, groups, supports = defaultdict(set), defaultdict(list), {}
    totals = defaultdict(int)
    n = 0
    with path.open(encoding="utf8", newline="") as f:
        for row in csv.DictReader(f):
            n += 1
            cube, panel, method = (row[k] for k in ("cube", "panel", "method"))
            case = (cube, row["label"], panel)
            require(method not in cases[case], f"Repeated record for {case} {method}")
            cases[case].add(method)
            m = check_counts(row)
            key = (m["visible"], row["start"], row["stop"], row["axis"], row["knots"])
            require(supports.setdefault(case, key) == key, f"Unmatched rows for {case}")
            for num, den in METRICS[panel]:
                if m[den]:
                    groups[panel, method, num, cube].append(m[num] / m[den])
            if panel == "full" and method == "two_slices":
                for key in ("visible", "total", "wrong_all"):
                    totals[key] += m[key]
    for key, counts in cases.items():
        expected = CONTROL if key[-1] == "full" else CONTROL | OTHER
        require(counts == expected, f"Unmatched methods {key}")
    for key in ("visible", "total", "wrong_all"):
        require(totals[key] == stats[key], f"Total mismatch for {key}")
    require(len(cases) == stats["strips"] + stats["extra_pairs"], "Missing strips")
    require(len({c[0] for c in cases}) + len(stats["empty_cubes"]) == stats["cubes"],
            "Missing cubes")
    print(f"{path.stem}    {n} records    {stats['cubes']} cubes    {stats['strips']} strips")

    means = defaultdict(dict)
    for (panel, name, num, cube), entries in groups.items():
        means[panel, name, num][cube] = 100 * mean(entries)
    for panel, metrics in METRICS.items():
        print("  ", panel, " ".join(k for k, d in metrics))
        for name, details in stats[panel].items():
            result = []
            for num, _ in metrics:
                mine = means[panel, name, num]
                value = mean(mine.values())
                require(isclose(value, details["pct"][num], abs_tol=1e-9), f"{panel} {name} {num}")
                result.append(f"{value:7.3f}")
                if num in details["two_slices_minus_this"]:
                    final = means[panel, "two_slices", num]
                    require(final.keys() == mine.keys(), "Non-paired delta")
                    diff = [final[c] - mine[c] for c in mine]
                    st = details["two_slices_minus_this"][num]
                    require(isclose(mean(diff), st["delta_pp"], abs_tol=1e-9), "Delta mismatch")
                    require(len(diff) == st["n"] and sum(v > 1e-10 for v in diff) == st["up"]
                            and sum(v < -1e-10 for v in diff) == st["down"], "Direction mismatch")
            print(f"    {name:22}", *result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("counts", nargs="*", type=Path, help="CSV with matching JSON summary")
    args = parser.parse_args()
    manifest()
    for source in args.counts or sorted((ROOT / "evidence").glob("*.csv")):
        verify(source)

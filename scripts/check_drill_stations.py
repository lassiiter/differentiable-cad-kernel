"""Audit paired strip stations against the original and reserved drill studies."""

import argparse
from collections import defaultdict
from itertools import product
from pathlib import Path

from check_bore_study import require
from check_drill_angles import bias, changes, limit, timing
from check_drill_crossings import motion, static
from check_drill_order import check_cases, motion as history_motion
from check_oblique_motion import distribution
from check_separated_motion import read
from probe_drill_crossings import angle_study
from probe_helix_clearance import cases, witness


def sweep(folder):
    specs = list(angle_study(True))[-2:]
    for label in ("before", "after"):
        rows = read(folder, label)["rows"]
        seq = product(specs, ("r0", "mixed"), range(21))
        for row, (spec, key, i) in zip(rows, seq, strict=True):
            require(spec.items() <= row.items(), spec)
            require(row["direction"] == key and row["h"] == i*5e-7, row["h"])
            require(row["segments"] == 48 and row["height_rows"] == 2, spec)
            switch = label == "before" and i >= (3 if key == "r0" else 8)
            require(row["topology"] and row["layout"] != switch, (label, key, i))
            require(row["changed"] == (8 if switch else 0) and row["replay"] < 1e-7, spec)
        print(label, len(rows), "steps", sum(q["layout"] for q in rows), "stable",
              "max replay", max(q["replay"] for q in rows))


def rates(folder, label, specs, height):
    stats = defaultdict(list)
    for n in (24, 48):
        rows = read(folder, label+str(n))["rows"]
        for spec, row in zip(specs, rows, strict=True):
            require(row["height_rows"] == height, spec)
            motion(row, spec, n, stats)
        print(label, n, len(rows), "orders", sum(len(q["probes"]) for q in rows), "directions")
    for key, values in stats.items():
        distribution(label+" "+key, values)


def helix_baseline(folder):
    rows = read(folder, "clearance")["rows"]
    count = 0
    for spec, row in zip(cases(), rows, strict=True):
        require(list(spec) == row["spec"], spec)
        w = row["witness"]
        require(abs(witness(*spec)["clearance"]-w["clearance"]) < 1e-8, spec)
        require(w["residual"] < 1e-10 and "vertices" in row["capture"], spec)
        step = row["step"]
        require(step["solids"] == 1 and step["valid"], spec)
        test = step["self_check"]
        hit = w["clearance"] < 0
        require(not test["error"] and test["faulty"] == hit, spec)
        require(test["reports"] == (["BOPAlgo_SelfIntersect"] if hit else []), spec)
        count += hit
    print("helix baseline", len(rows), "accepted", count, "self-intersections")


def geometry(folder):
    helix_baseline(folder)
    bias(folder, paired=True)
    changes(folder, paired=True)
    sweep(folder)
    pilot = read(folder, "pilot")["rows"]
    final = read(folder, "sweep")["rows"]
    errors = []
    for a, b in zip(pilot, final, strict=True):
        for k in ("1", "2", "4"):
            require(a[k]["mesh"] == b[k]["mesh"], a["angle"])
            errors.append(abs(a[k]["rate"]-b[k]["rate"]))
    require(max(errors) < 1e-12, max(errors))
    print(len(errors), "rates, max transpose change", max(errors))
    for label, sample, seed in (("static", False, 0), ("draw", True, 772091), ("reserved", True, 781307)):
        specs = list(angle_study(sample, seed))
        rows = read(folder, label)["rows"]
        stats = defaultdict(list)
        for row, spec in zip(rows, specs, strict=True):
            require(row["height_rows"] == 2, spec)
            static(row, spec, stats)
        for key, values in stats.items():
            distribution(label+" "+key, values)
        rates(folder, {"static": "motion", "draw": "sample"}.get(label, label), specs, 2)
    rates(folder, "fine", list(angle_study(True)), 4)
    limit(folder)
    for k in ("limits", "paired"):
        rows = read(folder, k)["rows"]
        require(rows == read(Path("docs/results/drill-crossings"), k)["rows"], k)
        print(k, len(rows), "unchanged")
    orders, four = read(folder, "orders"), read(folder, "four")
    require(all(q["height_rows"] == 2 for q in orders["rows"]+four["rows"]), "history rows")
    check_cases(orders, "orders", 48, False, parallel=True)
    results = history_motion(four, [80, 81, 104, 105])
    require(all(results.values()), "four-hole motion")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--skip-time", action="store_true")
    args = parser.parse_args()
    geometry(args.folder)
    if not args.skip_time:
        for key, height in (("old-time", 2), ("inter-time", 2), ("time1", 1), ("time2", 2), ("time4", 4)):
            timing(read(args.folder, key), False, height)

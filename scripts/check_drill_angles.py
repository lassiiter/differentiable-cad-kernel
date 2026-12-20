"""Audit crossing solids, default two-row motion and angular discretization."""

import argparse
from collections import defaultdict
from itertools import product
import math
from pathlib import Path

from check_bore_study import require
from check_drill_crossings import motion, static
from check_drill_order import check_cases, motion as history_motion
from check_oblique_motion import distribution
from check_separated_motion import read
from probe_angular_bias import fixtures
from probe_drill_crossings import angle_study, angled_cases, cases, reference
from probe_separated_drills import analytical, valid


def solids(folder, sample, *, right=False):
    label = ("right-sample" if sample else "right") if right else ("draw" if sample else "static")
    specs = cases(sample) if right else angle_study(sample)
    rows = read(folder, label)["rows"]
    stats = defaultdict(list)
    for row, spec in zip(rows, specs, strict=True):
        require(row.get("height_rows", 1) == (1 if right else 2), spec)
        static(row, spec, stats)
    print(label, len(rows), "orders")
    for key, values in stats.items():
        distribution(key, values)


def rates(folder, sample, *, fine=False):
    stats = defaultdict(list)
    for n in (24, 48):
        label = ("fine" if fine else "sample" if sample else "motion")+str(n)
        rows = read(folder, label)["rows"]
        passed = total = 0
        for i, (row, spec) in enumerate(zip(rows, angle_study(sample), strict=True)):
            require(row["height_rows"] == (4 if fine else 2), spec)
            # These negative steps changed layout on the independent
            # draw. Keep them in the denominator and require the trace.
            switches = {("r0", 5e-6), ("mixed", 5e-6)} if sample and i >= 14 and not fine else set()
            motion(row, spec, n, stats, switches=switches)
            total += len(row["probes"])
            passed += sum(p["ok"] for p in row["probes"])
        print(label, len(rows), "orders", passed, "/", total, "directional checks")
    for key, values in stats.items():
        distribution(key, values)


def limit(folder):
    rows = read(folder, "limit")["rows"]
    stats = defaultdict(list)
    for spec, row in zip(angled_cases(limit=True), rows, strict=True):
        require(row["height_rows"] == 2, spec)
        static(row, spec, stats)
    for key, values in stats.items():
        distribution("clearance "+key, values)


def bias(folder, *, paired=False):
    rows = read(folder, "sweep")["rows"]
    stats = defaultdict(list)
    for spec, row in zip(fixtures(), rows, strict=True):
        require(spec.items() <= row.items(), spec)
        angle = spec["angle"]
        goal = reference(spec["distance"], angle=angle)
        target = -math.radians(goal["overlap"])/math.tan(math.radians(angle))
        require(target == row["target"], spec)
        sizes = []
        for k in ("1", "2", "4"):
            q = row[k]
            require(q["valid"] and valid(q["mesh"]) and analytical(q["seeding"]), spec)
            require(abs(q["mesh"]["signed_mm3"]/goal["volume"]-1.) == q["volume_error"] < .01, spec)
            err = abs(q["rate"]-target)
            require(err == q["error"], spec)
            stats[k].append(err)
            sizes.append(q["mesh"]["vertices"])
        factor = 2 if paired else 3
        require(sizes[2]-sizes[0] == factor*(sizes[1]-sizes[0]) > 0, spec)
        if paired:
            require(row["2"]["error"] < .001 and row["4"]["error"] < .001, spec)
    for k, errors in stats.items():
        print("passes", sum(e < .001 for e in errors), "of", len(errors))
        distribution(k+" row angle error", errors)


def changes(folder, *, paired=False):
    rows = read(folder, "trace")["rows"]
    seq = product(list(angle_study(True))[-2:], (24, 48), (1, 2, 4), ("r0", "mixed"), (5e-6, 1e-6))
    for row, (spec, n, height, name, h) in zip(rows, seq, strict=True):
        key = n, height, name, h
        require(spec.items() <= row.items(), spec)
        require((row["segments"], row["height_rows"], row["direction"], row["h"]) == key, key)
        switch = not paired and height == 2 and h == 5e-6
        require(row["topology"] and row["layout"] != switch and row["replay"] < 1e-7, key)
        require(row["changed"] == (8 if switch else 0), key)
    print("trace", len(rows), "edits", sum(not r["layout"] for r in rows), "switches")


def timing(data, old, height):
    print("timing", data["extension"][:10], height, "rows, RSS KiB", data["peak_rss_kib"])
    for field, count in (("first", 1), ("rows", 5)):
        groups = defaultdict(list)
        for row, (i, spec) in zip(data[field], product(range(count), angle_study()), strict=True):
            require(row.get("repeat", 0) == i and row.get("height_rows", 1) == height, spec)
            require(spec.items() <= row.items(), spec)
            key = "separate" if row["distance"] > 2.25 else "right" if row["angle"] == 90. else "oblique"
            if old and key == "oblique":
                require("uncertified" in row["reason"], spec)
                groups["refusal"].append(row["refusal_ms"])
            else:
                groups[key+" vertices"].append(row["vertices"])
                for name in ("forward", "build", "capture", "reverse", "step", "replay"):
                    groups[key+" "+name].append(row[name+"_ms"])
        for key, values in groups.items():
            distribution(field+" "+key, values)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--static-only", action="store_true")
    args = parser.parse_args()
    folder = args.folder
    base = read(folder, "baseline")
    require(base["rows"] == read(Path("docs/results/drill-crossings"), "angles")["rows"], "prior")
    for sample in (False, True):
        solids(folder, sample)
        if not args.static_only:
            solids(folder, sample, right=True)
            rates(folder, sample)
    bias(folder)
    if not args.static_only:
        limit(folder)
        changes(folder)
        rates(folder, True, fine=True)
        for k in ("limits", "paired"):
            rows = read(folder, k)["rows"]
            require(rows == read(Path("docs/results/drill-crossings"), k)["rows"], k)
            print(k, len(rows), "unchanged")
        orders, four = read(folder, "orders"), read(folder, "four")
        require(all(q["height_rows"] == 2 for q in orders["rows"]+four["rows"]), "history rows")
        check_cases(orders, "orders", 48, False, parallel=True)
        results = history_motion(four, [80, 81, 104, 105])
        require(all(results.values()), "four-hole motion")
        timing(read(folder, "old-time"), True, 2)
        for n in (1, 2, 4):
            timing(read(folder, "time"+str(n)), False, n)

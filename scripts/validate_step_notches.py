"""Audit the cap order experiment, analytical trim checks and regression cohorts."""
import argparse
from collections import Counter, defaultdict
from itertools import product
import math
from pathlib import Path

import numpy as np

from validate_junction_crossings import corpus, moments, near
from validate_retained_junctions import check_curves, exchange, motion, require, rows, slots
from validate_step_transfer import timing


def trials(root):
    for name in ("variants", "ordered"):
        data = rows(root/"before", name)
        require(len(data) == 122, name)
        counts = defaultdict(Counter)
        for i, r in enumerate(data):
            require(r["test"]["pair"] == (i < 24), i)
            for mode, item in r["out"].items():
                require(item["valid"] and item["solids"] == 1, i)
                spline = mode.startswith("spline")
                require(item["faces"]["PLANE"] == (6 if spline else 8), i)
                if i < 24:
                    counts[mode][item["kinds"]["CIRCLE"]] += 1
                else:
                    require(item["ends"] < 1e-8, i)
                    counts[mode]["vertex passes"] += item["vertex"] < 1e-8
        print(name, dict(counts))
        require(counts["base"] == {6: 18, 8: 6, "vertex passes": 62}, name)
        if name == "variants":
            require(counts["pcurve"] == counts["base"], name)
            require(counts["unc1.0E-10"] == {7: 18, 8: 6, "vertex passes": 62}, name)
        else:
            require(counts["unc1.0E-10"] == {8: 24, "vertex passes": 98}, name)


def single(root):
    old, new = root/"before", root/"after"
    sides = [rows(p, name) for p in (old, new) for name in ("imports", "offsets")]
    outcomes = Counter()
    measures = defaultdict(list)
    for x, a, y, b in zip(*sides, strict=True):
        key = (x["group"], x["index"])
        outcomes[key[0]] += 1
        for q in (x, a, y, b):
            require((q["group"], q["index"]) == key and q["spec"] == x["spec"], key)
        require(x["target"] == y["target"] and x["reversed"] == y["reversed"], key)
        for r in (x, y):
            require(r["same"] and r["direct"] and r["wires"] == [1]*11, key)
            obj = r["default"]
            require(obj["valid"] and obj["solids"] == 1 and obj["curves"]["CIRCLE"] == 6, key)
            require(obj["kinds"] == {"PLANE": 8, "CYLINDER": 3}, key)
            center = np.array(r["target"][1:])/r["target"][0]
            require(obj["error"] < 1e-6 and math.dist(center, obj["centroid"]) < 1e-5, key)
            for mode in ("repair", "no_notch", "translated"):
                require(r[mode]["curves"]["CIRCLE"] == 6, key)
        lines, delta = check_curves(y["default"]["rims"], y, False)
        require(lines == 0, key)
        measures["rim"].append(delta)
        measures["volume"].append(y["default"]["error"])
        measures["centroid"].append(math.dist(center, y["default"]["centroid"]))
        for name, q in (("old", a), ("new", b)):
            for mode in ("default", "diagnostic"):
                stations = q[mode]
                require([len(v["ends"]) for v in stations] == [2, 1, 1]*2, key)
                require(max(max(v["ends"]) for v in stations) < 1e-8, key)
                error = max(v["dist"] for v in stations)
                if mode == "default":
                    measures[name+" vertex"].append(error)
                if name == "new" or mode == "diagnostic":
                    require(error < 1e-8, key)
    require(outcomes == dict(rails=24, randomized_rails=24, sweep=152, new=32), outcomes)
    require(sum(e >= 1e-8 for e in measures["old vertex"]) == 36, "baseline")
    print("Single", outcomes)
    for label, values in measures.items():
        print(label, "median p95 max", *np.quantile(values, [.5, .95, 1.]))


def paired(root):
    stats = Counter()
    measures = defaultdict(list)
    prior, current = (rows(root/k, "audit") for k in ("before", "after"))
    require(len(prior) == len(current) == 320, "audit")
    for i, (x, y) in enumerate(zip(prior, current, strict=True)):
        group = "original" if i < 24 else "additional" if i < 88 else "single"
        require(x["spec"] == y["spec"] and x["canonical"] == y["canonical"], i)
        require(x["uncertainty"] == 1e-6 and y["uncertainty"] in (1e-10, 1e-6), i)
        stats[group, "fine"] += y["uncertainty"] == 1e-10
        require(x["same"] and y["same"] and x["error"] == y["error"] < y["uncertainty"], i)
        require(x["circles"] == y["circles"] == (6 if i >= 88 else 8), i)
        measures["support"].append(y["error"])
        if i >= 88:
            continue
        for key in ("direct", "retained"):
            a, b = x[key], y[key]
            stats[group, key] += a["circles"] == 8
            require(a["circles"] in (6, 8) and b["circles"] == 8, i)
            for o in (a, b):
                require(o["valid"] and o["solids"] == 1 and o["kinds"] == dict(PLANE=8, CYLINDER=4), i)
                require(o["error"] < 1e-6 and o["center_error"] < 1e-5, i)
            require(max(b["interval"], b["vertex"]) < 1e-8, i)
            for metric in ("error", "center_error", "interval", "vertex"):
                measures[metric].append(b[metric])
    for group, n, changed in [("original", 6, 18), ("additional", 32, 32), ("single", None, 98)]:
        require(stats[group, "fine"] == changed, group)
        if n is not None:
            require(stats[group, "direct"] == stats[group, "retained"] == n, group)
    old, new = (rows(root/k, "double") for k in ("before", "after"))
    require(len(new) == 24 and sum(r["kinds"]["CIRCLE"] == 6 for r in old) == 18, "pairs")
    for a, b in zip(old, new, strict=True):
        require(dict(a, kinds=b["kinds"]) == b and b["raw"] == b["kinds"]["CIRCLE"] == 8, b)
        require(b["same"] and slots.valid(b["mesh"]) and b["valid"] and b["solids"] == 1, b)
    print("Baseline successes and fine exports", stats)
    for key, values in measures.items():
        print(key, len(values), "median p95 max", *np.quantile(values, [.5, .95, 1.]))


def regression(root):
    old, new = root/"before", root/"after"
    for key in ("near", "randomized", "motion", "frames", "raw"):
        require(rows(old, key) == rows(new, key), key)
    for key in ("rails", "randomized_rails"):
        data = rows(new, key)
        for a, b in zip(rows(old, key), data, strict=True):
            require(dict(a, direct=b["direct"], retained=b["retained"]) == b, key)
            for mode in ("direct", "retained"):
                require(check_curves(b[mode]["rims"], b, False)[0] == 0, key)
        motion(data, key)
    exchange(new)
    controls = root/"controls"
    near(controls/"after")
    moments(controls, expected=188)
    corpus(controls, captures=654, chord_wall=True)
    files = {f.name.split(".")[0] for f in (controls/"after").glob("*.json*")}
    require(len(files) == 56, "controls")
    for name in sorted(files):
        require(rows(controls/"before", name) == rows(controls/"after", name), name)
    print("All 56 control files match across the two builds")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--screen", action="store_true")
    args = parser.parse_args()
    trials(args.root)
    single(args.root)
    paired(args.root)
    if not args.screen:
        regression(args.root)
        timing(args.root)

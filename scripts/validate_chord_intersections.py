"""Replay chord-wall crossings, derivative probes and adjacent stock controls."""
import argparse
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from validate_arc_intersections import corpus, moments, near, require, rows, slots, stats


PRIOR = Path(__file__).resolve().parents[1]/"docs/results/intersection-volumes"


def imported(r, metrics):
    obj = r["direct"]
    require(r["same"] and obj == r["retained"], obj)
    require(obj["valid"] and obj["solids"] == 1, obj)
    require(obj["kinds"] == dict(PLANE=4, CYLINDER=2) and obj["edges"] == dict(LINE=8, CIRCLE=4), obj)
    for key, tol in (("distance", 1e-5), ("error", 1e-6), ("vertex", 1e-8)):
        if key == "vertex" and key not in obj:
            continue
        require(obj[key] < tol, (key, obj))
        metrics[key].append(obj[key])


def rates(r, sample, metrics):
    require(slots.valid(sample["mesh"]), r["spec"])
    for j, (x, y) in enumerate(zip(sample["gradient"], r["exact"], strict=True)):
        require(y != 0. and abs(x/y-1.) < .01, (r["spec"], x, y))
        metrics["slope", sample.get("count", 48), j].append(abs(x/y-1.))


def original(root):
    old = rows(root/"before", "chord")
    require(old == rows(PRIOR/"final", "chord") and len(old) == 60, "baseline")
    independent = rows(root/"before", "uncoupled")
    require(independent == rows(PRIOR/"final", "uncoupled"), "baseline mesh")
    require(sum(not r["valid"] for r in independent) == 24, "open mesh count")
    metrics = defaultdict(list)
    for name in ("uncoupled", "chord"):
        require(rows(root/"after", name) == rows(root/"fine", name), name)
    for i, (a, b, m) in enumerate(zip(old, rows(root/"fine", "chord"),
                                      rows(root/"fine", "uncoupled"), strict=True)):
        require(b["spec"] == a["spec"] == m["spec"] and b["exact"] == a["exact"], i)
        require(b["valid"] and m["valid"] and m["mesh"] == b["mesh"], i)
        require(m["gradient"] == b["gradient"], i)
        for k in ("direct", "retained"):
            require(dict(m[k], edges=b[k]["edges"]) == b[k], i)
        imported(b, metrics)
        rates(b, b, metrics)
    for key, vals in metrics.items():
        stats(("original", key), vals)


def extended(root):
    original_grid = rows(root/"fine", "chord")
    grid = rows(root/"fine", "sections")
    edits = rows(root/"fine", "motion132")
    intervals = rows(root/"fine", "intervals132")
    require(len(grid) == 156 and len(intervals) == 312, "placements")
    require(grid == rows(root/"after", "sections") and edits == rows(root/"after", "motion132"), "repeat")
    metrics = defaultdict(list)
    for i, (r, m) in enumerate(zip(grid, edits, strict=True)):
        require(r["spec"] == m["spec"] and i == r["index"] == m["index"], i)
        if i < 60:
            base = original_grid[i]
            for key in ("target", "center", "exact"):
                require(np.allclose(r[key], base[key], rtol=1e-11, atol=1e-10), (i, key))
        for j, item in enumerate((r, m["edited"])):
            require("vertex" in item["direct"], i)
            imported(item, metrics)
            report = intervals[2*i+j]
            require(report["index"] == i and report["edited"] == bool(j) and
                    report["spec"] == r["spec"] and report["multiplicity"] == [3]*8, i)
            for k in ("CIRCLE", "LINE", "end"):
                require(report[k] < 1e-8, (i, k))
                metrics[k].append(report[k])
        require([q["count"] for q in r["samples"]] == [48, 128], i)
        for q in r["samples"]:
            rates(r, q, metrics)
            require(q["seeds"]["full_fallback_params"] == q["seeds"]["local_probe_steps"] == 0, i)
            for k in ("velocity", "position", "normal", "position_vjp", "normal_vjp", "replay"):
                x = q[k]["error"] if k.endswith("_vjp") else max(q[k]) if k == "replay" else q[k]
                require(x < 1e-8, (i, k, x))
                metrics[k].append(x)
        require(m["gradient"] == r["samples"][0]["gradient"], i)
        require(m["cross"] == "TopologyChangedError" and len(m["edits"]) == 6, i)
        for e in m["edits"]:
            u = m["gradient"][e["j"]]
            a, b = e["values"]
            require(b["param"] > a["param"], (i, e))
            for item in (a, b):
                require(item["layout"] and item["valid"] and item["delta"] < 1e-8, (i, e))
                metrics["fresh vs replay"].append(item["delta"])
            for label in ("fresh", "frozen"):
                ref = (b[label]-a[label])/(b["param"]-a["param"])
                error = abs(ref-u)/max(1., abs(u))
                require(error < 1e-4, (i, e))
                metrics[label, e["factor"]].append(error)
    for label, vals in metrics.items():
        stats(("extended", label), vals)


def clearance(root):
    stages = [rows(root/k, "boundary132") for k in ("before", "after", "fine")]
    require(all(len(items) == 108 for items in stages), "boundary grid")
    metrics = defaultdict(list)
    for items in stages:
        print("clearance", Counter((r.get("valid"), "direct" in r,
                                    r.get("direct", {}).get("error", 1.) < 1e-6) for r in items))
    for i, (a, b, c) in enumerate(zip(*stages, strict=True)):
        require(a["spec"] == b["spec"] == c["spec"], i)
        require((b == a if c["margin"] <= 1e-6 else b == c), i)
        require(c["valid"] and "vertex" in c["direct"], i)
        imported(c, metrics)
        rates(c, c, metrics)
    for label, vals in metrics.items():
        stats(("clearance", label), vals)


def contacts(root):
    items = rows(root/"fine", "limits")
    require(items == rows(root/"before", "limits") and len(items) == 28, "events")
    counts = Counter((r.get("valid"), "gradient" in r, "step" in r,
                      r.get("step", {}).get("error", 1.) < 1e-6) for r in items)
    require(counts[False, True, False, False] == 6, counts)
    print("Contact controls (mesh, gradient, STEP, volume)", counts)


def external(root):
    for name, scale in (("independent", 1.), ("enlarged", 1000.)):
        items = rows(root/"fine", name)
        require(len(items) == (264 if scale == 1. else 108), name)
        refs = {k: rows(root/"fine", k) for k in ("sections", "boundary132")}
        positions = set()
        misses = defaultdict(set)
        metrics = defaultdict(list)
        for item in items:
            group, i = item["group"], item["index"]
            spec = refs[group][i]["spec"].copy()
            for key in ("depth", "k", "shift"):
                spec[key] *= scale
            require(item["spec"] == spec and (group, i) not in positions, (name, i))
            positions.add((group, i))
            for mode, n in (("original", 2), ("single", 1)):
                obj = item[mode]
                require(obj["valid"] and obj["solids"] == 1, (name, i))
                require(max(obj["error"], obj["gk"]) < 1e-6 and obj["distance"] < 1e-5, (name, i))
                ok = obj["vertex"] < 1e-8
                if not ok:
                    require(group == "boundary132", (name, i))
                    misses[mode].add(i)
                require(obj["edges"] == dict(CIRCLE=2*n, LINE=n+(6 if ok else 3)), (name, i))
                require(obj["kinds"] == dict(CYLINDER=n, PLANE=4 if ok else 3), (name, i))
                for key in ("vertex", "distance", "error", "gk"):
                    metrics[group, mode, key].append(obj[key])
        require(len(misses["original"]) == (40 if scale == 1. else 0), name)
        require(misses["original"] == misses["single"], name)
        print(name, "lost clipping face", len(misses["single"]))
        for key, vals in metrics.items():
            stats((name, key), vals)



def prior(root):
    for stage, controls in (("after", "controls"), ("fine", "fine-controls")):
        cases = ("imports", "offsets", "double", "audit", "near", "randomized", "frames",
                 "motion", "raw", "rails", "randomized_rails", "study", "refined", "stations", "segments")
        for name in cases:
            require(rows(root/stage, name) == rows(PRIOR/"final", name), (stage, name))
        folder = root/controls
        ref = PRIOR/"checks/after"
        names = {q.name.split(".")[0] for q in (folder/"after").glob("*.json*")}
        require(len(names) == 56, names)
        for name in sorted(names):
            require(rows(folder/"after", name) == rows(ref, name), (stage, name))
        near(folder/"after")
        moments(folder, previous=ref, expected=188)
        corpus(folder, previous=ref, captures=654, chord_wall=True)
        print(stage, "all 15 prior profiles and 56 stock files agree by row")


def timing(root):
    a, b = [rows(root/k, "paired") for k in ("before", "fine")]
    require(len(a) == 600, "timing")
    samples = defaultdict(list)
    for x, y in zip(a, b, strict=True):
        require(x["case"] == y["case"] and x["iteration"] == y["iteration"] and x["order"] != y["order"], y)
        require("failure" not in y and ("failure" in x) == (x["case"] < 24), (x, y))
        if x["iteration"]:
            for k in ("capture", "forward", "backward", "direct", "retained", "size"):
                if x["case"] < 24:
                    samples["recovered", k].append(y[k])
                else:
                    samples["paired", k].append((x[k], y[k]))
    for name, values in samples.items():
        require(len(values) == (216 if name[0] == "recovered" else 324), name)
        print(name, "median", np.median(values, axis=0), "p95", np.quantile(values, .95, axis=0))
    print("peak RSS in KiB", max(x["rss"] for x in a), max(y["rss"] for y in b))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--focus", action="store_true")
    args = parser.parse_args()
    original(args.root)
    extended(args.root)
    clearance(args.root)
    contacts(args.root)
    external(args.root)
    if not args.focus:
        prior(args.root)
        timing(args.root)

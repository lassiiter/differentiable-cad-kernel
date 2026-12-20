"""Replay the clipped semicircle and previous stock/STEP regression checks."""
import argparse
from collections import Counter, defaultdict
from pathlib import Path
import math

import numpy as np

from validate_step_notches import corpus, moments, near, require, rows, slots

PRIOR = Path(__file__).resolve().parents[1]/"docs/results/step-notches"


def stats(label, values):
    print(label, len(values), "median, p95, max", *np.quantile(values, [.5, .95, 1.]))


def exchange(root):
    diagnosis = rows(root, "diagnosis")
    require(len(diagnosis) == 10, "integration inputs")
    for i, r in enumerate(diagnosis):
        require(len(r["measures"]) == 6 and r["step"]["valid"], i)
        for v in r["measures"].values():
            require((abs(v["relative"]) > 1e-6) == (i % 2 == 0), i)
    original = rows(PRIOR/"controls/after", "ops")
    trial = rows(root/"trial", "ops")
    require(len(trial) == len(original) == 30, "trial")
    require([i for i, r in enumerate(trial) if r["step"]["error"] >= 1e-6] == [25], "depth")
    for stage in ("before", "after", "final"):
        data = rows(root/stage, "study")
        require(len(data) == 106, stage)
        counts = Counter()
        errors = defaultdict(list)
        for i, r in enumerate(data):
            s = r["spec"]
            if i < 30:
                require(original[i]["spec"] == [s["gap"], s["reverse"], s["operation"]], i)
            require(r["same"] and r["direct"] == r["retained"], i)
            o = r["direct"]
            group = s.get("operation", "overlap")
            # A tool wholly inside the side walls leaves two disjoint ends.
            count = 2 if group == "carve" and s["gap"] > 0. else 1
            require(o["valid"] and o["solids"] == count, i)
            if o["error"] >= 1e-6:
                counts[r["group"]] += 1
            if stage != "before" or group != "overlap":
                require(o["error"] < 1e-6 and o["distance"] < 1e-5, (stage, i))
                require(abs(o["gk"]/r["target"]-1.) < 1e-6, i)
            errors[group, "volume"].append(o["error"])
            errors[group, "centroid"].append(o["distance"])
            if group == "overlap":
                require(r["valid"] and slots.valid(r["mesh"]), i)
                if stage != "before":
                    cut = int(s["gap"] < 0.)
                    cylinders = 2+cut-int(r["group"] == "split")
                    require(o["kinds"] == dict(CYLINDER=cylinders, PLANE=3+cut), i)
                    require(o["edges"] == dict(CIRCLE=2*cylinders, LINE=3+3*cut+cylinders), i)
                    require(o["raw"] == 2*cylinders, i)
        require(counts == (dict(original=5, expanded=19, split=1) if stage == "before" else {}), counts)
        print(stage, "misses by group", dict(counts))
        for key, values in errors.items():
            stats(key, values)


def regressions(root):
    for stage, controls in (("after", "controls"), ("final", "checks")):
        for name in ("imports", "offsets", "double", "audit", "near", "randomized", "frames",
                     "motion", "raw", "rails", "randomized_rails"):
            require(rows(root/stage, name) == rows(PRIOR/"after", name), (stage, name))
        folder = root/controls
        near(folder/"after")
        moments(folder, previous=PRIOR/"controls/after", expected=188)
        corpus(folder, previous=PRIOR/"controls/after", captures=654, chord_wall=True)
        names = {f.name.split(".")[0] for f in (folder/"after").glob("*.json*")}
        require(len(names) == 56, "control files")
        for name in sorted(names-{"ops"}):
            require(rows(PRIOR/"controls/after", name) == rows(folder/"after", name), (stage, name))
        prior = rows(PRIOR/"controls/after", "ops")
        for i, (x, y) in enumerate(zip(prior, rows(folder/"after", "ops"), strict=True)):
            require(x["spec"] == y["spec"] and y["oriented"] and y["step"]["valid"], i)
            require(y["step"]["solids"] == x["step"]["solids"] and y["step"]["error"] < 1e-6, i)
            if x["spec"][2] != "overlap":
                require(x == y, i)
        print(stage, "prior controls and all 30 operations verified")


def slopes(root):
    original = rows(root/"before", "study")
    before = rows(root/"after", "study")
    final = rows(root/"final", "study")
    refined = rows(root/"final", "refined")
    for stage, data in zip(("before", "geometry", "paired", "bounded"),
                           (original, before, final, refined), strict=True):
        misses = Counter()
        refusals = []
        rates = defaultdict(list)
        errors = defaultdict(list)
        checks = Counter()
        for i, (init, base, result, r) in enumerate(zip(original, before, final, data, strict=True)):
            require(r["spec"] == init["spec"] and r["target"] == init["target"], i)
            require(base["direct"] == result["direct"], i)
            if r["spec"].get("operation", "overlap") != "overlap":
                require(init == r, i)
                continue
            require(r["valid"] and slots.valid(r["mesh"]), i)
            require(not r["seeds"]["local_probe_steps"] and not r["seeds"]["full_fallback_params"], i)
            rates["replay"].append(max(r["replay"]))
            for j, (u, v) in enumerate(zip(r["gradient"], r["exact"], strict=True)):
                if j == 1 and v < 0. and u >= 0.:
                    misses["sign"] += 1
                err = abs(u/v-1.) if v else abs(u)
                errors[j, bool(v)].append(err)
                if err > (.01 if v else 1e-8):
                    misses[j] += 1
            if r.get("failure"):
                require("matching tolerance" in r["failure"], (i, r["failure"]))
                refusals.append(i)
                continue
            require(len(r["rates"]) == 6, i)
            for e in r["rates"]:
                j = e["index"]
                u = r["gradient"][j]
                for x in e["values"]:
                    require(x[4], i)
                    checks["same layout" if x[3] else "changed"] += 1
                for method, v in zip(("fresh", "frozen"), e["rates"], strict=True):
                    rates[method, e["rel"]].append(abs(v-u)/max(1., abs(u)))
            edit = r["edit"]
            if stage in ("paired", "bounded"):
                require(edit["same"] and edit["direct"] == edit["retained"], i)
                o = edit["direct"]
                require(o["valid"] and o["solids"] == 1 and o["error"] < 1e-6 and o["distance"] < 1e-5, i)
                require(o["edges"] == r["direct"]["edges"] and o["kinds"] == r["direct"]["kinds"], i)
                rates["edited volume"].append(o["error"])
                rates["edited centroid"].append(o["distance"])
        print(stage, "misses", dict(misses), "refused cases", refusals, "edits", dict(checks))
        for name, vals in errors.items():
            stats(name, vals)
        for name, vals in rates.items():
            stats(name, vals)
        if stage in ("paired", "bounded"):
            require(not misses and max(rates["replay"]) < 1e-8, stage)
        if stage == "bounded":
            require(not refusals and checks == {"same layout": 1032}, stage)
            for method in ("fresh", "frozen"):
                for step in (.02, .005, .00125):
                    require(max(rates[method, step]) < 1e-4, (method, step))
        else:
            require(refusals == [25, 28, 38, 39, 40, 41, 50, 51, 52, 53], stage)
        require(len(errors[0, True]) == 86 and len(errors[1, True]) == 60, stage)


def stations(root):
    base = rows(root/"final", "refined")
    data = rows(root/"final", "stations")
    expected = {(i, n) for i, r in enumerate(base) if "gradient" in r for n in (48, 128, 512)}
    require(len(data) == len(expected) == 258, "stations")
    results = defaultdict(list)
    for r in data:
        i, n = r["index"], r["segments"]
        expected.remove((i, n))
        require(r["spec"] == base[i]["spec"] and r["exact"] == base[i]["exact"], i)
        require(r["valid"] and not r["seeds"]["local_probe_steps"] and not r["seeds"]["full_fallback_params"], i)
        for label in ("position", "normal", "velocity", "position_vjp", "normal_vjp", "replay"):
            value = r[label]
            if label.endswith("_vjp"):
                value = value["error"]
            if label == "replay":
                value = max(value)
            require(value < 1e-8, (i, n, label))
            results[label].append(value)
        for j, (x, y) in enumerate(zip(r["gradient"], r["exact"], strict=True)):
            error = abs(x/y-1.) if y else abs(x)
            require(error < (.01 if y else 1e-8), (i, n, j))
            results[n, j, bool(y)].append(error)
    for label, values in results.items():
        stats(label, values)


def segments(root):
    records = rows(root/"final", "segments")
    require(len(records) == len({tuple(r["spec"]) for r in records}) == 118, "offset chords")
    errors = defaultdict(list)
    for i, r in enumerate(records):
        require(r["same"] and r["direct"] == r["retained"], i)
        o = r["direct"]
        require(o["valid"] and o["solids"] == 1 and o["error"] < 1e-6 and o["distance"] < 1e-5, i)
        errors["offset volume"].append(o["error"])
        errors["offset centroid"].append(o["distance"])
        require([q["segments"] for q in r["samples"]] == [48, 128], i)
        for q in r["samples"]:
            require(q["valid"] and slots.valid(q["mesh"]), i)
            for j, (u, v) in enumerate(zip(q["gradient"], r["expected"], strict=True)):
                error = abs(u/v-1.) if v else abs(u)
                require(error < (.01 if v else 1e-8), (i, j))
                errors["offset", q["segments"], j].append(error)
    for label, values in errors.items():
        stats(label, values)



def chord(root):
    cases = rows(root/"final", "chord")
    require(cases == rows(root/"before", "chord") and len(cases) == 60, "chord comparison")
    counts = Counter()
    for i, r in enumerate(cases):
        if "failure" in r:
            require("cannot write CLOSED_SHELL" in r["failure"], i)
            counts["refused"] += 1
            continue
        require(r["valid"] and r["same"] and r["direct"] == r["retained"], i)
        o = r["direct"]
        require(o["valid"] and o["solids"] == 1, i)
        counts["measurements"] += int(o["error"] < 1e-6 and o["distance"] < 1e-5)
        for name, actual, exact in zip(("radius", "translation"), r["gradient"], r["exact"], strict=True):
            counts[name] += int(abs(actual/exact-1.) < .01)
    require(counts == dict(refused=24, measurements=30, radius=36, translation=8), counts)
    print("Separate wall crossing the closing line", dict(counts))
    independent = rows(root/"final", "uncoupled")
    for i, (r, m) in enumerate(zip(cases, independent, strict=True)):
        require(m["spec"] == r["spec"] and m["index"] == i, i)
        if "failure" in r:
            require(not m["valid"] and not m["mesh"]["closed"] and len(m["gradient"]) == 2, i)
            for key in ("direct_error", "retained_error"):
                require("cannot write CLOSED_SHELL" in m[key], i)
        else:
            require(m["valid"] and m["mesh"] == r["mesh"] and m["gradient"] == r["gradient"], i)
            for key in ("direct", "retained"):
                require(dict(m[key], edges=r[key]["edges"]) == r[key], i)
    print("Independent open meshes", sum(not r["valid"] for r in independent))



def timing(root):
    pair = [rows(root/k, "paired") for k in ("before", "final")]
    samples = defaultdict(list)
    clips = {i for i, r in enumerate(rows(root/"before", "study")) if r["spec"]["gap"] < 0.}
    for a, b in zip(*pair, strict=True):
        require(a["case"] == b["case"] and a["iteration"] == b["iteration"] and a["order"] != b["order"], a)
        require("failure" not in a and "failure" not in b, a)
        if a["iteration"]:
            for name in ("capture", "forward", "backward", "retained", "direct", "size"):
                samples[a["case"] in clips, name].append((a[name], b[name]))
    for name, vals in samples.items():
        require(len(vals) == 9*(60 if name[0] else 26), name)
        print(name, len(vals), "median", np.median(vals, axis=0), "p95", np.quantile(vals, .95, axis=0))
    print("peak RSS KiB", [max(r["rss"] for r in group) for group in pair])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--focus", action="store_true")
    args = parser.parse_args()
    exchange(args.root)
    slopes(args.root)
    stations(args.root)
    segments(args.root)
    chord(args.root)
    if not args.focus:
        regressions(args.root)
        timing(args.root)

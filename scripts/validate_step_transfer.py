"""Replay the STEP transfer experiment on archived or fresh records."""
import argparse
from collections import Counter, defaultdict
import math
from pathlib import Path

import numpy as np

from validate_retained_junctions import check_curves, controls, exchange, motion, require, rows, slots

PRIOR = Path(__file__).resolve().parents[1]/"docs/results/retained-junctions/after"


def orientations(root):
    for name, count in (("experiment", 48), ("sweep", 152)):
        cases = rows(root/"before", name)
        require(len(cases) == count, name)
        patterns = Counter()
        for r in cases:
            sign = r["sign"]
            near = r.get("clearance", 0.) < 1e-7
            losses = []
            for j, q in enumerate(r["results"]):
                require(q["valid"] and q["solids"] == 1 and 2*q["base"]+q["lid"] == j, r["index"])
                losses.append(len(q["lines"]))
            expected = [1, 2, 0, 1] if sign < 0 else [1, 0, 2, 1]
            require(losses == (expected if near else [0]*4), (r["index"], losses))
            patterns[tuple(losses)] += 1
        print(name, "line substitutions in four cap choices", patterns)


def transfer(root):
    before, after = root/"before", root/"after"
    metrics, outcomes, failed = defaultdict(list), Counter(), Counter()
    pairs = [rows(f, name) for name in ("imports", "entities") for f in (before, after)]
    for x, y, a, b, z in zip(*pairs, rows(after, "offsets"), strict=True):
        key = y["group"], y["index"]
        require(all((q["group"], q["index"]) == key for q in (x, a, b, z)), key)
        require(x["spec"] == y["spec"] == z["spec"] and x["target"] == y["target"], key)
        require(x["sha"] == a["sha"] and y["sha"] == b["sha"] and a["unchanged"] == b["unchanged"], key)
        changed = x["sha"] != y["sha"]
        require(changed == (y.get("clearance", 0.) < 1e-7), key)
        require(x["reversed"] == [False, False], key)
        require(y["reversed"] == [changed and y["sign"] < 0, changed and y["sign"] > 0], key)
        for m, n, rev in zip(a["caps"], b["caps"], y["reversed"], strict=True):
            require(m["axis"] == n["axis"] and m["face"] == n["face"], key)
            require(m["sense"] and n["sense"] != rev, key)
            direction = np.array(m["direction"])*(-1 if rev else 1)
            require(math.dist(n["direction"], direction) < 1e-12, key)
        for r, expected in ((x, 6-int(changed)), (y, 6)):
            require(r["direct"] and r["same"] and r["wires"] == [1]*11, key)
            shape = r["default"]
            require(shape["valid"] and shape["solids"] == 1 and shape["kinds"] == {"PLANE": 8, "CYLINDER": 3}, key)
            require(r["translated"]["curves"]["CIRCLE"] == 6, key)
            require(r["repair"]["valid"] and r["repair"]["curves"]["CIRCLE"] == expected, key)
            require(r["no_notch"]["valid"] and r["no_notch"]["curves"]["CIRCLE"] == 6, key)
            require(shape["curves"]["CIRCLE"] == expected, key)
            require(shape["error"] < 1e-6, key)
            center = np.array(r["target"][1:])/r["target"][0]
            require(math.dist(shape["centroid"], center) < 1e-5, key)
        metrics["volume"].append(y["default"]["error"])
        metrics["centroid"].append(math.dist(y["default"]["centroid"], center))
        for mode in ("default", "diagnostic"):
            stations = z[mode]
            require([len(q["ends"]) for q in stations] == [2, 1, 1]*2, key)
            metrics[mode+" vertex"].append(max(q["dist"] for q in stations))
            metrics[mode+" curve"].append(max(max(q["ends"]) for q in stations))
            require(metrics[mode+" curve"][-1] < 1e-8, key)
        require(metrics["diagnostic vertex"][-1] < 1e-8, key)
        if metrics["default vertex"][-1] >= 1e-8:
            failed[key[0]] += 1
            require(changed and key[0] in ("sweep", "new"), key)
        else:
            require(check_curves(y["default"]["rims"], y, False)[0] == 0, key)
        outcomes[key[0], changed] += 1
    require(outcomes == {("rails", True): 24, ("randomized_rails", True): 24,
                         ("sweep", True): 40, ("sweep", False): 112,
                         ("new", True): 10, ("new", False): 22}, outcomes)
    require(failed == {"sweep": 28, "new": 8}, failed)
    print("changed", outcomes, "vertex misses", failed)
    for k, vals in metrics.items():
        print(k, len(vals), "median, p95, max", *np.quantile(vals, [.5, .95, 1.]))


def competing(root):
    old, current = (rows(root/k, "double") for k in ("before", "after"))
    require(old == current and len(old) == 24, "competing notches")
    counts = Counter()
    for r in current:
        require(slots.valid(r["mesh"]) and r["valid"] and r["solids"] == 1, r)
        require(r["same"] and r["raw"] == 8 and r["faces"]["CYLINDER"] == 4, r)
        counts[r["kinds"]["CIRCLE"]] += 1
    print("competing notches, imported circle counts", counts)
    require(counts == {6: 18, 8: 6}, counts)


def baseline(folder):
    counts = Counter()
    data = rows(folder, "resolution")
    require(len(data) == 90, "resolution cases")
    for r in data:
        require(slots.valid(r["mesh"]), r)
        radius, d = 1.7, 1.7+r["gap"]
        beta = math.acos(d/radius)
        truth = [-10.*radius*(math.pi-2*beta), 20.*math.sqrt((radius-d)*(radius+d))]
        for j, name in enumerate(("radius", "translation")):
            counts[name] += int(abs(r["rates"][j]/truth[j]-1.) < .01)
        counts["wrong sign"] += int(r["rates"][1] < 0.)
    print("mesh volume slopes", counts)
    require(counts == {"radius": 58, "translation": 18, "wrong sign": 40}, counts)


def check(root):
    orientations(root)
    transfer(root)
    competing(root)
    after = root/"after"
    for name in ("rails", "randomized_rails"):
        data = rows(after, name)
        for old, r in zip(rows(PRIOR, name), data, strict=True):
            for key in ("direct", "retained"):
                require(check_curves(r[key]["rims"], r, False)[0] == 0, key)
            require(dict(old, direct=r["direct"], retained=r["retained"]) == r, name)
        motion(data, name)
    exchange(after)
    require(rows(after, "raw") == rows(PRIOR, "raw"), "STEP circles")
    for name in ("near", "randomized"):
        require(rows(after, name) == rows(PRIOR, name), name)
    baseline(after)
    controls(root)


def timing(root):
    cases = rows(root/"after", "imports")
    a, b = (rows(root/k, "paired") for k in ("before", "after"))
    plan = {(j, i) for j in range(10) for i in range(len(cases))}
    metrics = defaultdict(list)
    for x, y in zip(a, b, strict=True):
        j, i = x["iteration"], x["case"]
        plan.remove((j, i))
        require((y["iteration"], y["case"]) == (j, i) and x["order"]+y["order"] == 1, i)
        require(x["size"] > 0 and y["size"] > 0, i)
        if j:
            for key in ("capture", "retained", "direct"):
                metrics[any(cases[i]["reversed"]), key].append((x[key], y[key]))
    require(not plan, "timing coverage")
    for key, samples in metrics.items():
        values = np.array(samples)
        print(key, len(samples), "ms median", np.median(values, axis=0),
              "p95", np.sort(values, axis=0)[int(.95*len(values))],
              "paired ratio", np.median(values[:, 1]/values[:, 0]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    root = parser.parse_args().root
    check(root)
    timing(root)

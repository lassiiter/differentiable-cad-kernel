"""Check signed mesh volume, sampled rail motion, transfer and capture boundaries."""
import argparse
from collections import Counter, defaultdict
from itertools import product
import math
from pathlib import Path

import numpy as np

from validate_mesh_slopes import controls, require, rows, slots, slopes, solid_rates

PRIOR = Path(__file__).resolve().parents[1]/"docs/results/mesh-slopes/after"


def summary(label, values):
    print(label, len(values), "median p95 max", *np.quantile(values, [.5, .95, 1.]))


def neighbors(root):
    before, after = [rows(root/k, "neighbors") for k in ("before", "after")]
    require(before == rows(PRIOR, "neighbors") and len(after) == 184, "baseline")
    for k, values in (("before", before), ("after", after)):
        require(rows(root/k, "resolution") == rows(PRIOR, "resolution"), "original 90 probes")
        for r in values:
            require(slots.valid(r["mesh"]), r)
            require(np.allclose(r["truth"], solid_rates(r), atol=1.e-10, rtol=1.e-8), r)
        stats = Counter()
        for r in values:
            for e in r["edits"]:
                require(e["valid"], e)
                if "error" in e:
                    stats["rejected"] += 1
                else:
                    require(e["replay"] and e["same"] and max(e["distance"], e["normal"]) < 1e-8, e)
                    stats["replay"] += 1
        require(stats == dict(replay=332, rejected=36), stats)
        print(k, "neighbor edits", stats)
    changed = []
    for i, (x, y) in enumerate(zip(before, after, strict=True)):
        for key in ("scale", "angle", "depth", "shift", "reverse", "segments", "truth", "span"):
            require(x[key] == y[key], (i, key))
        require(max(abs(np.array(y["rates"])/y["truth"]-1)) < .01, i)
        if x != y:
            changed.append(i)
            require(x["span"] <= math.pi/16 and abs(x["rates"][1]/x["truth"][1]-1) >= .01, i)
    require(len(changed) == 38, changed)
    print("184 extended inputs pass, changed", len(changed))
    return changed


def boundaries(folder):
    counts = Counter()
    labels = product((.5, 1., 2.5), ("narrow", "interval", "pair", "sag"), (False, True), (-1., 1.))
    for spec, r in zip(labels, rows(folder, "bands"), strict=True):
        require(spec == (r["scale"], r["group"], r["reverse"], r["side"]), spec)
        require(slots.valid(r["base"]) and slots.valid(r["fresh"]), spec)
        group = r["group"]
        require(r["signature"] == (group != "interval"), spec)
        if folder.name == "after":
            reason = {"narrow": "rail layout changed", "sag": "rail layout changed",
                      "pair": "sampling changed", "interval": "TopologyChangedError"}[group]
            require(reason in r["refusal"] and r["same"] == (group == "pair"), spec)
        elif group == "interval":
            require("TopologyChangedError" in r["refusal"], spec)
        else:
            require(r["same"] and r["delta"] < 1e-8, spec)
        passed = abs(r["rates"][1]/r["truth"][1]-1) < .01
        counts[group, passed] += 1
        if folder.name == "after":
            require(passed == (group != "narrow" or r["side"] < 0), spec)
    print(folder.name, "boundary translation checks", counts)


def deficit(points, r):
    delta = np.diff(points, axis=0)
    h, dr, dx = delta.T
    require(np.all(h > 0.), "ordered cap")
    loss = np.sum(h-np.sin(h))
    rate = r*r*(1-np.cos(h))/2
    return np.array([r*r*loss/2, r*loss+rate@dr, rate@dx])


def decompose(row, checks):
    """Predict the prism deficit, accounting for a projected fan above its cap chords."""
    k = row["scale"]
    r = 1.7*k
    actual = np.array([row["mesh"]["signed_mm3"], *row["rates"]])-row["truth"]
    predicted = np.zeros(3)
    uniform = np.zeros(3)
    for strip in row["strips"]:
        a, b = [np.array(c) for c in strip["caps"]]
        require(np.allclose(a, b, atol=1e-8, rtol=1e-8), "matching stations")
        require(abs(a[0, 0]-strip["start"]) < 1e-8 and abs(a[-1, 0]-strip["end"]) < 1e-8, "cap ends")
        n = len(a)-1
        ins = np.array(strip["inside"])
        if strip["end"]-strip["start"] <= math.pi/16:
            checks["short intervals"].append(n)
        ordinary = np.linspace(a[0], a[-1], n+1)
        if n < 4:
            # The fan section is a scaled copy of the cap polygon above
            # the triangle through the projected center. The scale squared
            # averages to 1/3 between the cap and the mid-plane.
            require(ins.shape == (1, 4) and abs(ins[0, 3]-5*k) < 1e-8, "fan height")
            require(np.allclose(a, ordinary, atol=1e-7, rtol=1e-8), "fan intervals")
            require(np.allclose(ins[0, :3], (a[0]+a[-1])/2, atol=1e-7, rtol=1e-8), "projected center")
            triangle = deficit(np.stack((a[0], ins[0, :3], a[-1])), r)
            value = (deficit(a, r)+2*triangle)/3
            predicted += value
            uniform += value
        else:
            require(len(ins) == n-1 and np.allclose(ins[:, :3], a[1:-1], atol=1e-7, rtol=1e-8), "rulings")
            predicted += deficit(a, r)
            uniform += deficit(ordinary if strip["end"]-strip["start"] <= math.pi/16 else a, r)
    checks["decomposition"].append(max(abs(10*k*predicted-actual)))
    return 10*k*uniform+row["truth"]


def strips(root, indices):
    initial = rows(root/"before", "strips")
    for name in ("before", "after"):
        folder = root/name
        measurements = rows(folder, "strips")
        require(len(measurements) == 118, name)
        require([x["index"] for x in measurements if x["group"] == "previous"] == indices, name)
        checks = defaultdict(list)
        counts = Counter()
        for x, r, y in zip(initial, measurements, rows(folder, "short"), strict=True):
            require(r["mesh"] == y["mesh"] and slots.valid(y["mesh"]) and r["rates"] == y["rate"], r["index"])
            require(x["step"] == r["step"] and r["step"]["direct"] == r["step"]["retained"], r["index"])
            step = r["step"]["direct"]
            require(step["valid"] and step["solids"] == 1 and step["error"] < 1e-6, step)
            require(y["target"] == r["truth"] and len(r["strips"]) == 3, name)
            require(np.allclose(r["truth"][1:], solid_rates(dict(r, depth=-r["gap"])), rtol=1e-8, atol=1e-10), name)
            equal = decompose(r, checks)
            for label, rates in (("actual", r["rates"]), ("uniform", equal[1:])):
                for key, rate, target in zip(("radius", "translation"), rates, r["truth"][1:], strict=True):
                    err = abs(rate/target-1.)
                    counts[label, key] += int(err < .01)
                    checks[label+" "+key].append(err)
                counts[label, "wrong sign"] += int(rates[1] < 0.)
            checks["relative volume"].append(abs(r["mesh"]["signed_mm3"]/r["truth"][0]-1.))
            checks["vertices"].append(r["mesh"]["vertices"])
            checks["STEP error"].append(step["error"])
        print(name, counts)
        for key, values in checks.items():
            summary(key, values)
        require(len(checks["short intervals"]) == 110, name)
        require(max(checks["decomposition"]) < 1e-7, name)
        if name == "after":
            require(min(checks["short intervals"]) >= 4, name)
            require(counts["actual", "radius"] == counts["actual", "translation"] == 118, counts)


def differences(folder):
    data = rows(folder, "short")
    richardson = rows(folder, "high") if folder.name == "after" else [None]*len(data)
    results = defaultdict(list)
    for x, y in zip(data, richardson, strict=True):
        if y:
            require(y["rate"] == x["rate"] and y["mesh"] == x["mesh"], x["index"])
        require(max(x["replay"]) < 1e-8, x["index"])
        for i, (j, frac) in enumerate(product((0, 1), (.02, .01, .005))):
            e = x["edits"][i]
            require(e["j"] == j and e["frac"] == frac, e)
            require(e["step"] == min(1e-5*x["scale"], -x["gap"])*frac, e)
            require(e["transpose"] < 1e-7, e)
            for mode in ("fresh", "frozen"):
                z = e[mode]
                require(z["probes"] == [dict(layout=True, signature=True, valid=True)]*2, e)
                estimates = [("central", z)]
                if y and i % 3:
                    estimates.append(("extrapolated", y["edits"][i][mode]["rich"]))
                for label, est in estimates:
                    for key in ("velocity", "pos", "norm", "rate"):
                        value = est[key]
                        if key != "velocity":
                            value = abs(value-x[key][j])/max(1e-4, abs(x[key][j]))
                        results[mode, label, key].append(value)
                        if folder.name == "after" and label == "central" and value > 1e-4:
                            require(x["group"] == "random" and x["index"] == 8 and frac == .02, x["index"])
    for key, values in results.items():
        summary((folder.name, *key, "above 1e-4", sum(v > 1e-4 for v in values)), values)
        if key[1] == "extrapolated":
            require(len(values) == 472 and max(values) < (1e-4 if key[2] == "rate" else 1e-6), key)
        else:
            require(len(values) == 708, key)
            if folder.name == "after":
                require(sum(v > 1e-4 for v in values) == (0 if key[2] == "rate" else 4), key)


def timing(root):
    old, new = [rows(root/key, "paired") for key in ("before", "after")]
    truth = [rows(root/key, "short") for key in ("before", "after")]
    remaining = set(product(range(118), range(10)))
    groups = defaultdict(list)
    for x, y in zip(old, new, strict=True):
        i, j = x["case"], x["iteration"]
        remaining.remove((i, j))
        require((i, j) == (y["case"], y["iteration"]) and x["order"]+y["order"] == 1, i)
        for rec, source in zip((x, y), truth):
            require(rec["vertices"] == source[i]["mesh"]["vertices"] and rec["rate"] == source[i]["rate"], i)
        if j:
            for key in ("capture", "reverse", "replay", "vertices"):
                groups[key].append([x[key], y[key]])
    require(not remaining, "timing coverage")
    print("peak RSS KiB", *[max(x["rss"] for x in q) for q in (old, new)])
    for key, pairs in groups.items():
        a = np.array(pairs)
        print(key, len(a), "median", np.median(a, axis=0), "p95", np.quantile(a, .95, axis=0),
              "median ratio", np.median(a[:, 1]/a[:, 0]))


def depth(root):
    coverage = product((.085, .1, .17, .27, .44, .53), (.006, .04, .09, .16, .195),
                       (-1, 1), (False, True), (48, 128, 512))
    records = {k: rows(root/k, "depth") for k in ("before", "after")}
    counts = Counter()
    worst = defaultdict(float)
    for case, a, b in zip(coverage, records["before"], records["after"], strict=True):
        for key, x in (("before", a), ("after", b)):
            require(tuple(x[k] for k in ("beta", "width", "side", "reverse", "segments")) == case, case)
            require(slots.valid(x["mesh"]) and x["rate"][1] > 0., case)
            require(abs(x["rate"][0]/x["truth"][1]-1) < .01, case)
            require(np.allclose(x["truth"][1:], solid_rates(dict(x, depth=-x["gap"])), rtol=1e-8, atol=1e-10), case)
            err = abs(x["rate"][1]/x["truth"][2]-1)
            counts[key, case[0]] += int(err < .01)
            worst[key, case[0]] = max(err, worst[key, case[0]])
        if case[0] > math.pi/32:
            require(a == b, case)
    for key in records:
        passes = [counts[key, b] for b in (.085, .1, .17, .27, .44, .53)]
        print(key, "depth coverage", sum(passes), passes, "peak",
              [worst[key, b] for b in (.085, .1, .17, .27, .44, .53)])
        require(passes == [60 if key == "after" else 28, 28, 44, 52, 60, 60], key)



def check(root):
    slopes(root/"after")
    strips(root, neighbors(root))
    for name in ("before", "after"):
        boundaries(root/name)
        differences(root/name)
    depth(root)
    controls(root)
    for name in ("imports", "entities", "offsets", "double"):
        require(rows(root/"after", name) == rows(PRIOR.parents[1]/"step-transfer/after", name), name)
    print("STEP diagnostics match all 232 single and 24 competing junction cases")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    root = parser.parse_args().root
    check(root)
    timing(root)

"""Replay the depth sweep, single and double fan transitions, and regression studies."""
import argparse
from collections import Counter, defaultdict
from itertools import product
import math
from pathlib import Path

import numpy as np

from validate_short_strip_slopes import (
    controls, decompose, differences, require, rows, slots, slopes, summary,
)

PRIOR = Path(__file__).resolve().parents[1]/"docs/results/short-strip-slopes/after"


def integrals(q):
    """Integrate the box minus a half disk, adding back the segment beyond the wall."""
    k = q["scale"]
    w, height, y = 12*k, 10*k, 5*k+q["shift"]
    angle = math.radians(-q["angle"])
    r = 1.7*k
    x = w-r-q["gap"]
    beta = math.acos((w-x)/r)
    require(beta < min(angle, math.radians(73)-angle), q["index"])

    def section(radius, center):
        d = w-center
        half = np.sqrt(radius**2-d**2)
        removed = radius**2*np.arcsin(d/radius)+d*half
        area = w*height-removed
        first_x = height*w*w/2-removed*center-2*(radius**3*math.sin(angle)-half**3)/3
        first_y = w*height**2/2-removed*y-2*radius**3*math.cos(angle)/3
        return height*np.array([area, first_x, first_y, area*height/2])

    h = 1e-20*k
    jac = np.stack([section(r+1j*h, x), section(r, x+1j*h)]).imag/h
    return section(r, x), jac


def boundaries(root):
    for name, groups in (("bands", ("narrow", "interval", "pair", "sag")),
                         ("limits", ("narrow", "single", "two", "wide"))):
        labels = list(product((.5, 1., 2.5), groups, (False, True), (-1., 1.)))
        for build in ("before", "after"):
            records = rows(root/build, name)
            counts = Counter()
            for spec, r in zip(labels, records, strict=True):
                group = r["group"]
                require(spec == (r["scale"], group, r["reverse"], r["side"]), spec)
                require(slots.valid(r["base"]) and slots.valid(r["fresh"]), spec)
                require(r["signature"] == (group != "interval"), spec)
                stable = (name == "bands" and group == "narrow" and build == "after"
                          or group == "wide" or group in ("single", "two") and build == "before")
                if stable:
                    require(r["same"] and r["delta"] < 1e-8, spec)
                    counts["stable"] += 1
                else:
                    reason = {"interval": "TopologyChangedError", "pair": "sampling changed"}.get(
                        group, "rail layout changed")
                    require(reason in r["refusal"] and r["same"] == (group == "pair"), spec)
                    counts[reason] += 1
                passed = max(abs(np.array(r["rates"])/r["truth"]-1)) < .01
                counts["both slopes"] += int(passed)
                if build == "after":
                    require(passed, spec)
            print(build, name, counts)


def geometry(root):
    base = rows(root/"before", "geometry_deep")
    require(Counter(r["group"] for r in base) == dict(depth=360, random=96, two=24), "coverage")
    grid = list(product((.085, .1, .17, .27, .44, .53), (.006, .04, .09, .16, .195),
                        (-1, 1), (False, True), (48, 128, 512)))
    for build in ("before", "after"):
        folder = root/build
        sweep = rows(folder, "depth")
        require(len(sweep) == len(grid), "depth coverage")
        measures = rows(folder, "geometry_deep")
        checks, counts = defaultdict(list), Counter()
        for i, (old, r) in enumerate(zip(base, measures, strict=True)):
            for field in ("group", "index", "scale", "gap", "reverse", "angle", "shift",
                          "segments", "truth", "step", "moments", "jacobian"):
                require(r[field] == old[field], (i, field))
            if i < len(grid):
                sample = sweep[i]
                require(tuple(sample[k] for k in ("beta", "width", "side", "reverse", "segments"))
                        == grid[i], i)
                require(sample["rate"] == r["rates"] and sample["mesh"] == r["mesh"], i)
                require(all(sample[k] == r[k] for k in ("gap", "reverse", "angle", "segments", "truth")), i)
            require(slots.valid(r["mesh"]), i)
            step = r["step"]["direct"]
            require(step == r["step"]["retained"] and step["valid"] and step["solids"] == 1, i)
            checks["STEP"].append(step["error"])
            m, jac = integrals(r)
            require(np.allclose([m[0], *jac[:, 0]], r["truth"], atol=1e-10, rtol=1e-10), i)
            for label, ref in (("moments", m), ("jacobian", jac)):
                checks[label].append(np.max(abs(np.array(r[label])-ref)/np.maximum(1., abs(ref))))
            require(len(r["strips"]) == 3, i)
            uniform = decompose(r, checks)
            # Predict the decision independently from the two retained sweeps.
            beta = math.acos(1+r["gap"]/(1.7*r["scale"]))
            widths = [s["end"]-s["start"] for s in old["strips"][:2]]
            score = sum((2*math.sin(u/2))**2 for u in widths if u <= math.pi/16)
            change = build == "after" and beta > math.pi/32 and score > .152*math.sin(beta)**2
            require(change == (old["strips"] != r["strips"]), i)
            counts["changed"] += int(change)
            counts[r["group"], "all"] += 1
            checks["volume"].append(abs(r["mesh"]["signed_mm3"]/m[0]-1))
            for key, value in zip(("radius", "translation", "uniform translation"),
                                  [*r["rates"], uniform[2]], strict=True):
                expected = r["truth"][1 if key == "radius" else 2]
                require(value*expected > 0, i)
                err = abs(value/expected-1)
                counts[r["group"], key] += int(err < .01)
                checks[key].append(err)
                if i < 360:
                    checks["grid "+key].append(err)
        print(build, counts)
        for key, values in checks.items():
            summary(key, values)
        require(max(checks["STEP"]+checks["moments"]+checks["jacobian"]) < 1e-6, build)
        require(max(checks["decomposition"]) < 1e-7 and max(checks["volume"]) < .01, build)
        require(max(checks["radius"]) < .01, build)
        if build == "after":
            require(max(checks["translation"]) < .01, build)
            require(sum(x < .01 for x in checks["uniform translation"]) == 458, build)
            require(counts["changed"] == 176, build)
        else:
            require([counts[k, "translation"] for k in ("depth", "random", "two")] == [304, 86, 20], build)


def motion(folder):
    results = defaultdict(list)
    for x, y in zip(rows(folder, "motion_deep"), rows(folder, "geometry_deep"), strict=True):
        for key in ("group", "index", "scale", "gap", "angle", "shift", "reverse", "segments", "mesh"):
            require(x[key] == y[key], (key, x["index"]))
        require(x["rate"] == y["rates"] and x["target"] == y["truth"], x["index"])
        require(max(x["replay"]) < 1e-8, x["index"])
        for (j, frac), e in zip(product((0, 1), (.02, .01, .005)), x["edits"], strict=True):
            require((e["j"], e["frac"]) == (j, frac) and e["transpose"] < 1e-7, e)
            require(e["step"] == min(1e-5*x["scale"], -x["gap"])*frac, e)
            for mode in ("fresh", "frozen"):
                z = e[mode]
                require(z["probes"] == [dict(layout=True, signature=True, valid=True)]*2, e)
                estimates = [("central", z)]
                if frac != .02:
                    estimates.append(("extrapolated", z["rich"]))
                for label, estimate in estimates:
                    for key in ("velocity", "pos", "norm", "rate"):
                        err = estimate[key]
                        if key != "velocity":
                            err = abs(err-x[key][j])/max(1e-4, abs(x[key][j]))
                        results[mode, label, key].append(err)
    for key, values in results.items():
        summary((folder.name, *key), values)
        require(len(values) == (2880 if key[1] == "central" else 1920), key)
        require(max(values) < 1e-4, key)


def timing(root, study, reference, size):
    old, new = [rows(root/key, study) for key in ("before", "after")]
    if study == "original":
        source = [rows(root/"after", reference)]*2
    else:
        source = [rows(root/key, reference) for key in ("before", "after")]
    remaining = set(product(range(size), range(10)))
    groups = defaultdict(list)
    for x, y in zip(old, new, strict=True):
        i, j = x["case"], x["iteration"]
        remaining.remove((i, j))
        require((i, j) == (y["case"], y["iteration"]) and x["order"]+y["order"] == 1, i)
        for rec, data in zip((x, y), source):
            require(rec["vertices"] == data[i]["mesh"]["vertices"] and rec["rate"] == data[i]["rates"], i)
        if j:
            for key in ("capture", "reverse", "replay", "vertices"):
                groups[key].append([x[key], y[key]])
    require(not remaining, "timing coverage")
    print(study, "peak RSS KiB", *[max(x["rss"] for x in q) for q in (old, new)])
    for key, pairs in groups.items():
        a = np.array(pairs)
        print(study, key, len(a), "median", np.median(a, axis=0), "p95", np.quantile(a, .95, axis=0),
              "median ratio", np.median(a[:, 1]/a[:, 0]))


def regression(root):
    after = root/"after"
    for name in ("bands", "depth"):
        require(rows(root/"before", name) == rows(PRIOR, name), name)
    for name in ("neighbors", "resolution", "short", "strips", "high", "chord", "differences",
                 "imports", "entities", "offsets", "double"):
        require(rows(after, name) == rows(PRIOR, name), name)
    print("Prior 90, 184 and 118 measurements and all STEP transfer diagnostics match")
    slopes(after)
    differences(after)
    controls(root)
    from validate_arc_seeding import geometry as slots_geometry, pairs
    slots_geometry(after)
    pairs(after, "pose")
    probes = [p for x in rows(after, "pose") for p in x["probes"]]
    stable = sum(all(e["layout"] for e in p["ends"]) for p in probes)
    require(sum(p["ok"] for p in probes) == stable == 85 and len(probes) == 160, "slot pairs")
    require(sum(max(p["errors"].values()) >= 1e-6 for p in probes) == 12, "slot errors")
    require(sum(abs(x["rates"][2]) >= 1e-7 for x in rows(after, "edits")) == 13, "angle")
    affected = {}
    for i, (q, pose) in enumerate(zip(rows(after, "angular"), rows(after, "pose"), strict=True)):
        require(q["index"] == i and q["spec"] == pose["spec"] and q["off"] == 0, i)
        require(q["velocity"] == len(q["errors"]), i)
        if q["errors"]:
            affected[i] = q["velocity"]
        for z in q["errors"]:
            require(math.dist(z["native"], z["rigid"]) < 1e-8, i)
            require(len(z["frozen"]) == 2 and
                    all(math.dist(z["native"], v) > 1e-6 for v in z["frozen"]), i)
    require(affected == {9: 4, 12: 2, 13: 8}, affected)
    print("Slot rim velocity disagreements on both frozen steps", affected)


def chord_end(root):
    grid = list(product((.1, .16, .24, .36, .48, .63, .85), (.005, .04, .09, .16, .195),
                        ("line", "arc"), (False, True), (48, 128, 512)))
    for build in ("before", "after"):
        stats, passes = defaultdict(list), Counter()
        for spec, r in zip(grid, rows(root/build, "chord_end"), strict=True):
            b, width, mode, rev, n = spec
            require((r["beta"], r["width"], r["mode"], r["reverse"], r["segments"]) == spec, spec)
            alpha = b-min(.125, b*.5) if mode == "line" else b+.075
            require(r["alpha"] == alpha and r["joint"] == alpha+b+width, spec)
            require(slots.valid(r["mesh"]), spec)
            a = min(alpha, b)
            truth = [-17*(math.pi-b-a), 17*(math.sin(b)+math.cos(b)*math.tan(a))]
            require(np.allclose(np.array(r["jacobian"])[:, 0], truth, rtol=1e-8, atol=1e-10), spec)
            dr, dx = abs(np.array(r["rate"])/truth-1)
            require(dr < .01 and dx < 1, spec)
            passes[mode] += int(dx < .01)
            stats[mode, "radius"].append(dr)
            stats[mode, "translation"].append(dx)
        print(build, "chord end", passes)
        require(passes == (dict(line=174, arc=164) if build == "before" else dict(line=210, arc=210)), build)
        for key, values in stats.items():
            summary(key, values)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    root = parser.parse_args().root
    geometry(root)
    chord_end(root)
    boundaries(root)
    for key in ("before", "after"):
        motion(root/key)
    regression(root)
    timing(root, "paired", "geometry_deep", 480)
    timing(root, "original", "resolution", 90)

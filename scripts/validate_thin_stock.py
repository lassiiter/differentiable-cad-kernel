"""Independent checks for an enclosed circular segment close to a stock face."""
import argparse
import gzip
from collections import Counter, defaultdict
import math
from pathlib import Path

import numpy as np

from validate_half_disk import disks, measure_motion
from validate_lower_arcs import check_step, corpus, error, moments, require, slots
from validate_shallow_openings import near, report, rows
from validate_wall_clearance import scales

PRIOR = Path(__file__).resolve().parents[1]/"docs/results/shallow-openings/after"


def seeds(stats):
    require(stats["local_probe_steps"] == stats["full_fallback_params"] == 0, stats)


def placed(root):
    folder = root/"after"
    original, direct = (rows(root/"before", name) for name in ("inside", "clear_step"))
    require(original == rows(PRIOR, "inside") and direct == rows(PRIOR, "clear_step"), "baseline")
    old, metrics = Counter(), defaultdict(list)
    wires = rows(folder, "wires")
    require(len(wires) == 160, "wires")
    for i, (r, s, a, t, exterior) in enumerate(zip(
            rows(folder, "inside"), rows(folder, "clear_step"), rows(folder, "axis_inside"),
            rows(folder, "thin")[:80], rows(folder, "near"), strict=True)):
        spec = dict(exterior["spec"], gap=-exterior["spec"]["gap"])
        require(spec == r["spec"] == s["spec"] == a["spec"] == t["spec"] == original[i]["spec"], i)
        baseline = original[i].get("mesh", {}).get("closed")
        ok = all(direct[i].get(key, {}).get("valid") for key in ("direct", "retained"))
        old[baseline, ok] += 1
        require(slots.valid(r["mesh"]) and abs(r["volume"]/s["volume"]-1.) < 1e-9, i)
        for j, q in enumerate([s, r]):
            check_step(q, s["volume"])
            w = wires[2*i+j]
            require(w["placed"] == bool(j) and w["index"] == i and slots.valid(w["mesh"]), i)
            require(w["direct"] == w["retained"] == [2, 2] and len(w["loops"]) == 2, i)
            if not j:
                require(w["theta"] == s["parameters"], i)
            for loop in w["loops"]:
                require(loop["outer"] == 4 and loop["diameters"] == 1 and loop["inner"] > 3, i)
                require(abs(loop["gap"]-spec["gap"]) < 1e-10 and loop["residual"] < 1e-8 and
                        abs(loop["sweep"]-math.pi) < 1e-8, i)
        seeds(r["stats"])
        seeds(a["seeds"])
        for key in ("moments", "fine"):
            metrics[key].append(error(r[key], np.array(r["target"])))
        jac = np.array(t["high"])
        require(jac.shape == (8, 4), i)
        metrics["jacobian"].append(error(r["jacobian"], jac))
        metrics["reverse"].append(error(r["reverse"], jac @ [.2, -.5, .6, .1]))
        require(len(a["edits"]) == 8, i)
        for j, e in enumerate(a["edits"]):
            require(e["j"] == j and e["layout"], i)
            for key in ("fresh", "frozen"):
                for k in ("worst", "normal"):
                    metrics[key, k].append(e[key][k])
    print("old closed and STEP", old)
    require(old[True, True] == 51 and old[False, True] == old[False, False] == 14 and
            old[None, False] == 1, old)
    for key, values in metrics.items():
        report(key, values)
        require(max(values) < 1e-6, key)


def reference(row):
    r, x, y, angle, _, h, _, dx = row["theta"]
    angles = [angle, angle+73., angle+180.]
    if angles[1]:
        angles.append(0.)
    require(angles == row["angles"], row["index"])
    count = 2*len(angles)
    rate = np.zeros((4, count, 3))
    dn = np.zeros_like(rate)
    p, n = [], []
    for i, a in enumerate(angles*2):
        c, s = math.cos(math.radians(a)), math.sin(math.radians(a))
        p.append([x+dx+r*c, y+r*s, h if i >= len(angles) else 0.])
        n.append([-c, -s, 0.])
        rate[0, i] = [c, s, 0.]
        rate[1, i, 0] = rate[3, i, 0] = 1.
        if i % len(angles) < 3:
            dn[2, i] = math.pi/180.*np.array([s, -c, 0.])
            rate[2, i] = -r*dn[2, i]
    return np.array(p), np.array(n), rate, dn


def motion(folder):
    data = rows(folder, "thin")
    require(Counter(r["group"] for r in data) == {"inside":80, "random":32, "junction":30}, "cases")
    metrics, slopes, changes = defaultdict(list), defaultdict(list), Counter()
    for i, r in enumerate(data):
        group, gap = r["group"], r["spec"]["gap"]
        require(i == r["index"] and slots.valid(r["mesh"]) and max(r["replay"]) < 1e-8, i)
        seeds(r["seeds"])
        check_step(r, r["volume"])
        require(r["direct_caps"] == r["retained_caps"] == [2, 2], i)
        for key in ("direct", "retained"):
            require(r[key]["kinds"]["CYLINDER"] == 2, i)
            metrics["volume"].append(abs(r[key]["volume"]/r["volume"]-1.))
            metrics["center"].append(math.dist(r[key]["centroid"], r["occt"]["centroid"]))
        require(len(r["caps"]) == 2, i)
        for c in r["caps"]:
            require(c["outer"] == 4 and c["residual"] < 1e-8 and abs(c["gap"]-gap) < 1e-10, i)
        p, n, rate, dn = reference(r)
        require(len(set(r["idx"])) == len(p) and len(set(r["loc"])) == len(p), i)
        metrics["position"].append(float(abs(r["position"]-p).max()))
        metrics["normal"].append(error(r["normal"], n))
        metrics["velocity"].append(error(r["velocity"], rate))
        for key, ref in (("pos_vjp", rate), ("normal_vjp", dn)):
            metrics[key].append(error(r[key], ref.reshape(4, -1) @ np.linspace(-.7, .8, p.size)))
        changes[group, r["cross"]] += 1
        require(r["cross"] in ("TopologyChangedError", "CadBuildError"), i)
        edits = r["edits"]
        require(len(edits) == 24, i)
        for z, (a, b) in enumerate(zip(edits[::2], edits[1::2], strict=True)):
            col = z//3
            j = (0, 1, 3, 7)[col]
            require(a["j"] == b["j"] == j and a["step"] == -b["step"] < 0., i)
            for e in (a, b):
                require(e["signature"] and e["valid"] and "replay_error" not in e, i)
                if not e["layout"]:
                    changes[group, j] += 1
            for mode in ("fresh", "frozen", "fresh_n", "frozen_n"):
                if mode.startswith("fresh") and not (a["layout"] and b["layout"]):
                    continue
                delta = (np.array(b[mode])-a[mode])/(b["actual"]-a["actual"])
                value = error(delta, (dn if mode.endswith("_n") else rate)[col])
                slopes[mode, z%3].append(value)
                if value > 1e-6:
                    changes[group, j, mode] += 1
    print("refusals, switches, slope misses", changes)
    for name, vals in metrics.items():
        report(name, vals)
    for key, vals in slopes.items():
        report(key, vals)
        mode, k = key
        require(max(vals) < 1e-6 and len(vals) == ((550, 562, 564)[k] if mode.startswith("fresh") else 568), key)
    require(changes == {("inside", "TopologyChangedError"):80, ("random", "TopologyChangedError"):32,
                        ("junction", "CadBuildError"):30, ("junction", 3):20,
                        ("junction", 0):4, ("junction", 1):4}, changes)
    for name, vals in metrics.items():
        require(max(vals) < {"center":1e-5, "volume":1e-6, "position":1e-8}.get(name, 1e-7), name)


def display(root):
    before, after = (rows(root/name, "precision") for name in ("before", "after"))
    require(len(before) == len(after) == 172, "precision coverage")
    cases = rows(root/"after", "thin")
    path = root/"measureDisplay.log"
    raw = path.read_text() if path.exists() else gzip.decompress(path.with_suffix(".log.gz").read_bytes()).decode()
    lines = raw.splitlines()
    require(len(lines) == len(cases), "display rows")
    counts = Counter()
    for a, b in zip(before, after, strict=True):
        i = b["index"]
        require(i == a["index"] and a["group"] == b["group"] == cases[i]["group"], i)
        if b["side"] == "opening":
            require(a == b and "CadBuildError" in b["error"], i)
            counts["junction refusals"] += 1
            continue
        require(a["side"] == b["side"] == "enclosed", i)
        index, target, actual, rounded, flat, repeated, missing, distance = map(float, lines[i].split())
        require(i == index and target == cases[i]["spec"]["gap"] and abs(target-actual) < 1e-10, i)
        require(repeated == missing == 0 and rounded == cases[i]["caps"][0]["display_gap"], i)
        require((flat == 0) == (rounded > 0.) == b["valid"] == (b["flat"] == 0), i)
        if a.get("valid"):
            counts["old valid"] += 1
            require(b["valid"], i)
        counts["new valid" if b["valid"] else "flat"] += 1
    print("display", counts)
    require(counts == {"junction refusals":30, "old valid":57, "new valid":98, "flat":44}, counts)



def controls(root):
    folder = root/"after"
    near(folder)
    moments(root, previous=PRIOR, expected=188)
    corpus(root, previous=PRIOR, captures=654, chord_wall=True)
    scales(folder, 48)
    disks(folder, expected_refusals=())
    _, passed, refused, errors, switches = measure_motion(folder, expected_refusals=())
    require((len(passed), len(refused), len(errors), len(switches)) == (188, 48, 0, 10), "legacy movement")
    for path in PRIOR.glob("*.json.gz"):
        name = path.name.split(".")[0]
        if name in ("paired", "clear_step", "inside", "disk", "motion", "scale", "precise", "integrals"):
            continue
        for a, b in zip(rows(PRIOR, name), rows(folder, name), strict=True):
            if name == "near":
                require(dict(a, cross="TopologyChangedError") == b, name)
            elif name == "moments":
                require(a["gap"] == b["gap"] and a["reverse"] == b["reverse"], name)
                for key in ("values", "slope"):
                    require(error(b[key], np.array(a[key])) < 1e-7, name)
            else:
                require(a == b, name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    root = parser.parse_args().root
    motion(root/"after")
    placed(root)
    display(root)
    controls(root)

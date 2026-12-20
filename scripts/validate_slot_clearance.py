"""Validate the lateral wall experiments, derivatives, exports and previous controls."""
import argparse
from collections import Counter, defaultdict
from itertools import product
import math
from pathlib import Path
import sys

import numpy as np

from probe_slot_clearance import cases, NAMES, slots
from validate_arc_seeding import check_walls, geometry
from validate_tangent_openings import clearance, native, require, rows

PRIOR = Path(__file__).resolve().parents[1]/"docs/results/cap-indexing"


def gates(folder):
    maxima = defaultdict(float)
    displays = 0
    for (s, gap), r, prior in zip(cases(), rows(folder, "motion"), rows(folder, "clearance"), strict=True):
        require(r["spec"] == prior["spec"] == s and r["gap"] == prior["gap"] == gap, s)
        require(r["ok"] and slots.valid(r["mesh"]) and r["stock_nodes"] == 8, s)
        require(prior["rates"] == r["rates"] and prior["replay"] < 1e-7, s)
        native(r["seeds"])
        native(r["seeding"])
        v, dv = slots.target(s, s["q"])
        center = [10.+s["shift"]*(1.-3000./v), 7.5, 5.]
        for name in ("direct", "retained", "reference"):
            z = r[name]
            require(z["valid"] and z["solids"] == 1, s)
            for goal in (v, r["reference"]["volume"]):
                error = abs(z["volume"]/goal-1.)
                require(error < 1e-6, s)
                maxima["STEP volume"] = max(maxima["STEP volume"], error)
            for goal in (center, r["reference"]["centroid"]):
                error = math.dist(goal, z["centroid"])
                require(error < 1e-5, s)
                maxima["centroid"] = max(maxima["centroid"], error)
            if name != "reference":
                require(z == prior[name] and z["kinds"] == dict(PLANE=8, CYLINDER=4 if s["split"] else 2), s)
                check_walls(s, s["q"], z["walls"])
                x = max(w["center"][0]+w["radius"] for w in z["walls"])
                require(abs(20.-x-gap) < 1e-10, s)
        require(abs(r["measured_gap"]-gap) < 1e-10, s)
        require(abs(r["mesh"]["signed_mm3"]/v-1) < .01 and max(map(abs, r["rates"][2:])) < 1e-7, s)
        slope = max(abs(a/b-1.) for a, b in zip(r["rates"][:2], dv, strict=True))
        require(slope < .01 and len(r["velocity"]) == 4 and max(r["velocity"]) < 1e-6, s)
        maxima["slope"] = max(maxima["slope"], slope)
        maxima["velocity"] = max(maxima["velocity"], *r["velocity"])
        require(len(r["corners"]) == 8, s)
        for c in r["corners"]:
            require(c["distance"] < 1e-8 and max(math.dist(a, b) for a, b in
                    zip(c["actual"], c["expected"], strict=True)) < 1e-6, s)
        for key in ("display", "replay32"):
            require(("float64" in r[key] and "zero-area" in r[key]) if gap < 1e-6 else r[key] == "ok", s)
        displays += r["display"] != "ok"
        for step, e in zip((.05*gap, -.05*gap, 2*(gap-1e-6)), prior["edits"], strict=True):
            require(e["delta"] == step and e["valid"] and e["signature"] and e["layout"]
                    and e["replay"] and e["error"] < 1e-7, e)
        dims = product((*NAMES, "mixed"), (.05*gap, .025*gap))
        for (name, step), q in zip(dims, r["probes"], strict=True):
            require((name, step) == (q["name"], q["step"]) and q["ok"], s)
            require(len(q["errors"]) == 7 and max(q["errors"].values()) < 1e-6, q)
            key = "5%" if step == .05*gap else "2.5%"
            maxima[key] = max(maxima[key], *q["errors"].values())
            for sign, e in zip((1, -1), q["ends"], strict=True):
                require(sign == e["sign"] and e["signature"] and e["layout"] and not e["changed"]
                        and e["fresh"] and e["replay"] and max(e["position"], e["normal"]) < 1e-7, s)
                maxima["replay"] = max(maxima["replay"], e["position"], e["normal"])
        for g, e in zip((1.01e-8, 9.9e-9, 0., -1e-8, -5e-7, -.01), r["stale"], strict=True):
            require(e["gap"] == g, s)
            for k in ("fresh", "replay", "normals"):
                require(e[k] == "ok" if g > 1e-8 else e[k].startswith("CadBuildError"), e)
    print(folder.name, "16 slots, 160 pairs, 32 STEP imports, display refusals", displays, dict(maxima))


def boundary(folder):
    data = rows(folder, "boundary")
    require(len(data) == 132, "boundary")
    counts = Counter()
    errors = []
    for (scale, split, angle), start in zip(product((1., 4.), (False, True), (0., 19., -26.)),
                                            range(0, 132, 11), strict=True):
        limit = 1e-8+32*sys.float_info.epsilon*20*scale
        gaps = [20*scale-math.nextafter(20*scale-d, sign) for d in (limit, 1e-6)
                for sign in (math.inf, -math.inf)]
        for g, r in zip(gaps+[5e-7, 8e-7, 2e-8, 5e-9, 0., -1e-8, -5e-7], data[start:start+11], strict=True):
            require(r["inputs"] == [scale, split, angle, g], r)
            if g <= limit:
                require("uncertified" in r["error"] and "mesh" not in r, r)
                counts["refused"] += 1
                continue
            counts["accepted"] += 1
            native(r["seeds"])
            require(slots.valid(r["mesh"]), r)
            target = (3000.-10.*(12.+math.pi))*scale**3
            slope = -10.*(12.+math.tau)*scale**2
            require(abs(r["mesh"]["signed_mm3"]/target-1.) < .01 and abs(r["rates"][0]/slope-1.) < .01, r)
            require(abs(r["rates"][1]) < 1e-7, r)
            step = r["step"]
            require(step["valid"] and step["solids"] == 1 and abs(step["volume"]/target-1.) < 1e-6, r)
            require(step["kinds"] == dict(PLANE=8, CYLINDER=4 if split else 2), r)
            errors.append(abs(r["step_gap"]-g))
            if r["display"] != "ok":
                require("float64" in r["display"], r)
                counts["display refusal"] += 1
    require(max(errors) < 1e-10, errors)
    print("Boundary", counts, "maximum STEP gap error", max(errors))


def regressions(root):
    old, new = root/"before", root/"final"
    clearance(old)
    require(rows(old, "clearance") == rows(PRIOR/"after", "clearance"), "clearance reproduction")
    for stage in ("after", "final"):
        gates(root/stage)
    for s in ("after", "final"):
        for key in ("clearance", "contacts", "motion"):
            require(rows(root/s, key) == rows(new, key), key)
    for a, b in zip(rows(old, "contacts"), rows(new, "contacts"), strict=True):
        require(a["spec"] == b["spec"] and a["gap"] == b["gap"], a)
        if a["gap"] == -1e-8:
            require(not a["valid"] and "rates" in a, a)
        if b["gap"] <= 1e-8:
            require("error" in b and "rates" not in b, b)
        else:
            require(b["valid"] and "rates" in b, b)
    boundary(new)
    circles = Counter()
    for r in rows(new, "double"):
        require(slots.valid(r["mesh"]) and r["valid"] and r["solids"] == 1, r)
        require(r["same"] and r["raw"] == 8 and r["faces"]["CYLINDER"] == 4, r)
        circles[r["kinds"]["CIRCLE"]] += 1
    require(circles == {6: 18, 8: 6}, circles)
    offsets = rows(new, "offsets")
    require(len(offsets) == 232, "junction cohort")
    misses = Counter()
    for r in offsets:
        for mode in ("default", "diagnostic"):
            stations = r[mode]
            require([len(z["ends"]) for z in stations] == [2, 1, 1]*2, r["index"])
            require(max(max(z["ends"]) for z in stations) < 1e-8, r["index"])
            if max(z["dist"] for z in stations) >= 1e-8:
                misses[mode, r["group"]] += 1
    require(misses == {("default", "sweep"): 28, ("default", "new"): 8}, misses)
    print("Separate STEP controls, imported circle counts", circles, "vertex misses", misses)
    for group in ("pose smotion index detached rectangle slot edited angular tilt micro near sweep local "
                  "polygon quality depth geometry_deep chord_end bands limits").split():
        require(rows(new, group) == rows(PRIOR/"after", group), group)
    geometry(new)
    for a, b in zip(rows(new, "edits"), rows(PRIOR/"after", "edits"), strict=True):
        for r in (a, b):
            r.pop("reference")
        require(a == b, "edited slot")
    for key in ("edits", "pose"):
        require(rows(root/"reserve", key) == rows(PRIOR/"reserve", key), key)
    print("Prior slot, reserve, polygon, quality, depth and tilt controls passed")


def timing(root, name):
    remaining = set(product(range(16), range(17)))
    stages = [root/k for k in ("before", "final")]
    samples = defaultdict(list)
    rates = [[r.get("rates") for r in rows(d, "clearance")] for d in stages]
    data = [rows(d, name) for d in stages]
    for a, b in zip(*data, strict=True):
        key = i, j = a["case"], a["iteration"]
        remaining.remove(key)
        require(key == (b["case"], b["iteration"]) and a["order"]+b["order"] == 1, key)
        for r, reference in zip((a, b), rates, strict=True):
            require(r["error"] < 1e-7 and r["rates"] == reference[i], key)
        if j:
            for op in ("capture", "replay", "backward"):
                samples["restored" if i < 8 else "unchanged", op].append((a[op], b[op]))
    require(not remaining, name)
    print(name, "peak RSS KiB", [max(r["rss"] for r in group) for group in data])
    for key, values in sorted(samples.items()):
        x = np.array(values)
        print(key, len(x), "median", np.median(x, axis=0), "p95", np.quantile(x, .95, axis=0),
              "ratio", np.median(x[:, 1]/x[:, 0]) if key != ("restored", "backward") else "old failed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--skip-time", action="store_true")
    args = parser.parse_args()
    regressions(args.root)
    if not args.skip_time:
        for name in ("paired", "repeat"):
            timing(args.root, name)

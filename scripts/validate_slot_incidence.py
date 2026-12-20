"""Inspect tangent junctions of a slot and check the stored trials."""
import argparse
from itertools import product
import json
import math
from pathlib import Path
import random
import resource
from statistics import median
import tempfile
from time import perf_counter_ns

import torch

from check_bore_study import require
from check_separated_motion import read
from localize_slot_velocity import localize
import probe_obround_slots as slots


def angles(group):
    if group == "sweep":
        return [27.+i/20. for i in range(-20, 21)]
    if group == "near":
        return [math.degrees(math.atan(.5))+i*.001 for i in range(-10, 11)]
    if group == "micro":
        # Phase of an interior grid station measured at 26.6 degrees
        # on the left semicircle. Sample both sides of its collision.
        center = 26.6+math.degrees(math.asin(.000344149423176))
        return [center+i*j for i in (1., -1.) for j in
                (.01, .005, .002, .001, .0005, .0002, .0001, .00005, .00002, .00001)]
    raise ValueError(group)


def specs(group):
    if group == "edited":
        for split, angle, (r, length) in product(
                (False, True), (-27., -26.6, 26.6, 27.),
                ((1., 6.), (.98, 6.), (1.02, 6.), (1., 5.88), (1., 6.12))):
            yield dict(cut=True, split=split, angle=angle, q=[r, length])
    else:
        variants = [False] if group == "sweep" else [False, True]
        for split, angle in product(variants, angles(group)):
            yield dict(cut=True, split=split, angle=angle, q=[1., 6.])


def capture(folder, group):
    data = dict(**slots.header(), rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for s in specs(group):
            try:
                if group == "edited":
                    row = dict(spec=s)
                    slots.run(row, Path(tmp)/"plate.step")
                else:
                    row = localize(s, 1e-5)
            except Exception as exc:
                row = dict(spec=s, error=str(exc))
            data["rows"].append(row)
    (folder/(group+".json")).write_text(json.dumps(data, allow_nan=False)+"\n")


def motion(folder, group):
    expected = specs(group)
    if group == "local":
        expected = [s for s in slots.cases() for _ in range(2)]
    data = read(folder, group)
    failed = errors = 0
    maximum = 0.
    for i, (s, row) in enumerate(zip(expected, data["rows"], strict=True)):
        require(s == row["spec"], s)
        if "error" in row:
            require("topology changed" in row["error"] or "correspondence" in row["error"], row)
            errors += 1
            continue
        require(row["step"] == (5e-6 if group == "local" and i % 2 else 1e-5), s)
        require(bool(row["misses"]) == (row["maximum"] > 1e-6), s)
        failed += bool(row["misses"])
        maximum = max(maximum, row["maximum"])
    print(folder.name, group, len(data["rows"]), "velocity failures", failed,
          "refusals", errors, "maximum evaluated error", maximum)
    return failed, errors


def geometry(folder, key):
    data = read(folder, key)
    expected = slots.cases() if key == "slot" else specs("edited")
    volumes, centers, slopes = [], [], []
    for s, r in zip(expected, data["rows"], strict=True):
        require(r["spec"] == s and slots.target(s, s["q"]) == (r["expected"], r["slopes"]), s)
        require(slots.valid(r["mesh"]) and abs(r["mesh"]["signed_mm3"]/r["expected"]-1.) < .01, s)
        require(r["seeds"]["local_probe_steps"] == 2 and not r["seeds"]["full_fallback_params"], s)
        ref = r["reference"]
        require(ref["solids"] == 1 and ref["valid"] and ref["error"] < 1e-8, s)
        for k in ("direct", "retained"):
            a = r[k]
            require(a["valid"] and a["solids"] == 1 and a["kinds"] == {
                "PLANE": 8 if s["cut"] else 4, "CYLINDER": 4 if s["split"] else 2}, s)
            volumes.append(a["error"])
            centers.append(math.dist(a["centroid"], ref["centroid"]))
        slopes.extend(abs(a/b-1.) for a, b in zip(r["rates"], r["slopes"], strict=True))
    print(folder.name, key, len(volumes), "STEP maximum", max(volumes), max(centers), "slope", max(slopes))
    require(max(volumes) < 1e-8 and max(centers) < 1e-7 and max(slopes) < .01, key)


def pairs(folder):
    failures = passes = changed = 0
    for s, r in zip(slots.cases(), read(folder, "smotion")["rows"], strict=True):
        require(s == r["spec"] and (r["target"], r["expected"]) == slots.target(s, s["q"]), s)
        require(r["seeding"]["local_probe_steps"] == 2 and slots.valid(r["mesh"]), s)
        for (name, h), q in zip(product(("radius", "span", "mixed"), (1e-5, 5e-6)), r["probes"], strict=True):
            require((name, h) == (q["name"], q["step"]) and [e["sign"] for e in q["ends"]] == [1, -1], s)
            for e in q["ends"]:
                require(e["fresh"] and e["replay"] and e["signature"] and max(e["position"], e["normal"]) < 1e-7, s)
                require(e["layout"] == (e["changed"] == 0), s)
                if not e["layout"]:
                    require(not s["cut"], s)
                    changed += 1
            if max(q["errors"].values()) >= 1e-6:
                require(folder.name == "before" and s["cut"] and not q["ok"]
                        and min(q["errors"][k] for k in ("fresh_speed", "frozen_speed")) > 1e-4, s)
                failures += 1
            else:
                require(q["ok"] == all(e["layout"] for e in q["ends"]), s)
                if q["ok"]:
                    require(len(q["errors"]) == 7, s)
                passes += q["ok"]
    expected = (44, 8) if folder.name == "before" else (52, 0)
    require((passes, failures) == expected and changed == 77, (passes, failures, changed))
    print(folder.name, passes, "pairs passing,", failures, "speed failures,", changed, "layout changes")


def sample(p):
    t = p.initial_theta(dtype=torch.float64)
    start = perf_counter_ns()
    v, f, _, _, _, meta = p.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    ready = perf_counter_ns()
    replay = meta.handle.evaluate_frozen_f64_bytes(t.tolist())
    end = perf_counter_ns()
    grad, = torch.autograd.grad(slots.volume(v, f), t)
    done = perf_counter_ns()
    error = (torch.frombuffer(bytearray(replay), dtype=t.dtype).reshape(-1, 3)-v.detach()).abs().max()
    return dict(capture=(ready-start)/1e6, replay=(end-ready)/1e6, backward=(done-end)/1e6,
                error=float(error), rates=grad.tolist())


def timing(folder):
    plans = [slots.plan(s) for s in slots.cases()]
    data = dict(**slots.header(), rows=[dict(spec=s, first=sample(p), repeats=[])
                                        for s, p in zip(slots.cases(), plans, strict=True)])
    rng = random.Random(970327)
    for _ in range(8):
        for i in rng.sample(range(len(plans)), len(plans)):
            data["rows"][i]["repeats"].append(sample(plans[i]))
    data["rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    (folder/"time.json").write_text(json.dumps(data, allow_nan=False)+"\n")


def check_time(folder):
    data = read(folder, "time")
    for spec, row in zip(slots.cases(), data["rows"], strict=True):
        require(spec == row["spec"] and len(row["repeats"]) == 8, spec)
        expected = slots.target(spec, spec["q"])[1]
        for sample in [row["first"], *row["repeats"]]:
            require(sample["error"] < 1e-7 and all(abs(x/y-1.) < .01
                    for x, y in zip(sample["rates"], expected, strict=True)), spec)
            require(min(sample[k] for k in ("capture", "replay", "backward")) > 0., spec)
    for cut, k in product((False, True), ("capture", "replay", "backward")):
        vals = [r[k] for row in data["rows"] if row["spec"]["cut"] == cut for r in row["repeats"]]
        print(folder.name, "cut" if cut else "tool", k, "median", median(vals),
              "p95", sorted(vals)[math.ceil(.95*len(vals))-1], "worst", max(vals))


def poses(root):
    for cut in (False, True):
        previous = set()
        for name in ("before", "final"):
            hits, errors, angular, changes = set(), [], [], 0
            for i, (s, r) in enumerate(zip(slots.cases(), read(root/name, "pose")["rows"], strict=True)):
                require(r["spec"] == dict(s, shift=0.) and "error" not in r, i)
                if s["cut"] != cut:
                    continue
                require(slots.valid(r["mesh"]) and r["seeding"]["local_probe_steps"] == 2, s)
                ends = [0., 10.] if cut else [-1., 11.]
                for corner, item in zip(product((-1, 1), (-1, 1), ends), r["corners"], strict=True):
                    require(tuple(item["corner"]) == corner and item["distance"] < 1e-8, s)
                    errors.extend(math.dist(u, v) for u, v in zip(item["actual"], item["expected"], strict=True))
                require(abs(r["rates"][3]) < 1e-7, s)
                if abs(r["rates"][2]) >= 1e-7:
                    a, b = r["angular_volume"]
                    require(a["layout"] and b["layout"], s)
                    angular.append((i, r["rates"][2], (a["fresh"]-b["fresh"])/2e-5,
                                    (a["frozen"]-b["frozen"])/2e-5))
                probes = product(("radius", "span", "angle", "shift", "mixed"), (1e-5, 5e-6))
                for (coord, step), q in zip(probes, r["probes"], strict=True):
                    require((q["name"], q["step"]) == (coord, step) and
                            [e["sign"] for e in q["ends"]] == [1, -1], s)
                    changes += sum(not e["layout"] for e in q["ends"])
                    good = all(e["fresh"] and e["signature"] and e["layout"] and e["replay"]
                               and max(e["position"], e["normal"]) < 1e-7 for e in q["ends"])
                    require(q["ok"] == (good and max(q["errors"].values()) < 1e-6), s)
                    if q["ok"]:
                        hits.add((i, coord, step))
            require(previous <= hits and max(errors) < 1e-6 and len(errors) == 256, name)
            previous = hits
            require([r[0] for r in angular] == ([10, 14] if cut else []), angular)
            require((len(hits), changes) == (((48 if name == "before" else 56), 32) if cut else (19, 100)), hits)
            print(name, "cut" if cut else "tool", len(hits), "passes, changes", changes,
                  "max corner error", max(errors), "angular volume failures", angular)



def check(root, with_time):
    poses(root)
    # (wrong velocities, explicit refusals). These are recorded outcomes
    # of four revisions. Keep failures visible in the historical archive.
    trials = {
        "before": ((4, 0), (29, 0), (42, 0), (24, 4)),
        "intermediate": ((0, 0), (4, 0), (42, 0), (24, 4)),
        "second": ((0, 26), (0, 28)),
        "final": ((0, 0), (0, 0), (0, 0), (0, 4)),
    }
    for name, results in trials.items():
        folder = root/name
        groups = ("near", "micro") if name == "second" else ("local", "sweep", "near", "micro")
        require(tuple(motion(folder, k) for k in groups) == results, name)
        if name != "second":
            geometry(folder, "slot")
            pairs(folder)
        if name in ("before", "final"):
            geometry(folder, "edited")
            if with_time:
                check_time(folder)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--run", choices=["near", "micro", "edited", "time"])
    parser.add_argument("--skip-time", action="store_true")
    args = parser.parse_args()
    if args.run == "time":
        timing(args.folder)
    elif args.run:
        capture(args.folder, args.run)
    else:
        check(args.folder, not args.skip_time)

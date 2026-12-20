"""Fit three cavity dimensions from independently integrated mass properties."""
import argparse
from itertools import product
import json
import math
from pathlib import Path
import tempfile

import cadquery as cq
import solidgrad as dc

from check_bore_study import require
from check_separated_motion import read
from probe_plate_moments import local, raw, solve
from validate_stepped_cavities import pilot, profile, reference, target

TRUTH = (2.75, 3., .25)
POSE = dict(angle=17., tx=0., ty=2., tz=0., center=[10., 7.5], height=10.)
STARTS = ([2.45, 3.5, -.1], [3.1, 2.6, .5])


def specs():
    for rounded, low, blind, start in product((False, True), (False, True), (False, True), STARTS):
        yield dict(rounded=rounded, low=low, blind=blind, reverse=False, count=1, start=start)


def coordinates(s, q):
    return ([1.5] if not s["blind"] else [])+list(q)+[POSE["angle"], POSE["ty"]]


def program(s):
    m = dc.Model()
    r, d, u = [m.param(k, v) for k, v in zip(("radius", "depth", "slide"), s["start"], strict=True)]
    plate = m.cube(20., 15., 10.)
    if s["rounded"]:
        plate = plate.fillet_edges(1.5, direction=(0., 0., 1.))
    if not s["blind"]:
        plate = plate - m.cylinder(1.5, 12.).translate(5.+u, 6., -1.)
    plate = plate - m.cylinder(r, d+1.).translate(5.+u, 6., -1. if s["low"] else 10.-d)
    return m.compile(plate.rotate(POSE["angle"], 0., 0.).translate(0., POSE["ty"], 0.))


def recover(row, path):
    s = row["spec"]
    x = coordinates(s, TRUTH)
    observed = pilot.describe(reference(s, x), target(s, x)[0])
    row["observed"] = observed
    p = program(s)
    q = solve(p, POSE, local(POSE, raw(observed)), 48, row["steps"])
    row["fit"] = q.tolist()
    for edit in (0., .1):
        x = coordinates(s, [TRUTH[0], TRUTH[1]+edit, TRUTH[2]])
        v = target(s, x)[0]
        trial = q+q.new_tensor([0., edit, 0.])
        p.export_step(trial, path)
        shape = cq.importers.importStep(str(path)).val()
        row["exports"].append(dict(delta=edit, q=trial.tolist(), step=profile(shape, s, x, v),
                                   reference=profile(reference(s, x), s, x, v)))


def check(data):
    errors, counts, conditions, volume, centers = [], [], [], [], []
    for s, row in zip(specs(), data["rows"], strict=True):
        require(row["spec"] == s and "error" not in row, row)
        steps = row["steps"]
        require(steps[0]["x"] == s["start"] and row["fit"] == steps[-1]["x"], s)
        require(max(map(abs, steps[-1]["residual"])) < 1e-8 and len(steps) <= 10, s)
        obs = row["observed"]
        require(obs["valid"] and obs["solids"] == 1 and obs["error"] < 1e-8, s)
        errors.extend(abs(a-b) for a, b in zip(row["fit"], TRUTH, strict=True))
        counts.append(len(steps))
        conditions.extend(step["condition"] for step in steps)
        for d, record in zip((0., .1), row["exports"], strict=True):
            a, b = record["reference"], record["step"]
            require(record["delta"] == d and record["q"] == [x+y for x, y in zip(row["fit"], [0., d, 0.])], s)
            require(a["kinds"] == b["kinds"] and all(
                k["valid"] and k["solids"] == k["shells"] == 1 and k["profile"] < 1e-7
                and k["error"] < 1e-6 for k in (a, b)), s)
            require(all(u == v and abs(x-y) < 1e-6
                        for (u, x), (v, y) in zip(a["areas"], b["areas"], strict=True)), s)
            volume.append(b["error"])
            centers.append(math.dist(a["centroid"], b["centroid"]))
    require(max(errors) < 1e-6 and max(centers) < 1e-5, "fit")
    print(len(counts), "fits, evaluations", min(counts), max(counts), "condition", min(conditions), max(conditions))
    print("maximum dimension error", max(errors), "STEP", len(volume), max(volume), max(centers))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.check:
        check(read(args.folder, "recovery"))
    else:
        data = dict(**pilot.header(), rows=[])
        with tempfile.TemporaryDirectory() as tmp:
            for s in specs():
                row = dict(spec=s, steps=[], exports=[])
                data["rows"].append(row)
                try:
                    recover(row, Path(tmp)/"recovered.step")
                except Exception as exc:
                    row["error"] = repr(exc)
                print(s, len(row["steps"]), row.get("error", ""), flush=True)
                (args.folder/"recovery.json").write_text(json.dumps(data, allow_nan=False)+"\n")
        check(data)

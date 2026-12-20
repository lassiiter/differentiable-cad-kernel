"""Recheck wall crossing geometry, station motion and mesh slope limitations."""
import argparse
from itertools import product
import math
from pathlib import Path

from validate_half_disk import disks, measure_motion
from validate_slot_incidence import check_time, read, require, slots
from validate_wall_clearance import clearance, scales


def reference(gap, r=1.7):
    d = r+gap
    dy = math.sqrt(r*r-d*d)
    angle = math.acos(d/r)
    return (1200.-10.*(math.pi*r*r/2.-r*r*angle+d*dy),
            -10.*r*(math.pi-2.*angle), 20.*dy)


def geometry(folder, key):
    rows = read(folder, key)["rows"]
    valid, slopes, imports, refused = set(), set(), [], []
    if key == "contact":
        specs = [(g, w, -21.) for w, g in product((False, True), (0., -1e-5, -5e-5, -.0001, -.001, -.01, -.1))]
    else:
        specs = [(g, w, a) for a, g, w in product((-17., -39., -61.),
                 (-6e-6, -2.5e-5, -9e-5, -.000101, -.000125, -.00018, -.0003, -.0008), (False, True))]
    for i, (row, spec) in enumerate(zip(rows, specs, strict=True)):
        s = row["spec"]
        require((s["gap"], s["reverse"], s["angle"]) == spec, i)
        target, dr, _ = reference(s["gap"])
        ref = row["reference"]
        require(ref["valid"] and ref["solids"] == 1 and abs(ref["volume"]/target-1.) < 1e-9, i)
        if "error" in row:
            refused.append(i)
        if row.get("oriented"):
            require(slots.valid(row["mesh"]) and abs(row["mesh"]["signed_mm3"]/target-1.) < .01, i)
            valid.add(i)
            if abs(row["rates"][0]/dr-1.) < .01:
                slopes.add(i)
        for name in ("direct", "retained"):
            if name not in row:
                require(name+"_error" in row or "error" in row, i)
                continue
            obj = row[name]
            require(obj["valid"] and obj["solids"] == 1 and abs(obj["volume"]/target-1.) < 1e-6
                    and math.dist(obj["centroid"], ref["centroid"]) < 1e-5, i)
            imports.append(i)
    print(folder.name, key, "valid", len(valid), "of", len(rows), "STEP", len(imports),
          "slopes", len(slopes), "refused", refused)
    require(imports == sorted(list(valid)*2), key)
    return valid, slopes


def stations(folder):
    rows = read(folder, "strips")["rows"]
    native, adjoint, errors = [], [], {step: [] for step in (1e-7, 5e-8, 2.5e-8)}
    for i, row in enumerate(rows):
        s = row["spec"]
        if not row.get("mesh", {}).get("closed"):
            require(i == 11, i)
            continue
        require(slots.valid(row["mesh"]) and max(row["junctions"]) < 1e-8, i)
        require(not row["seeds"]["local_probe_steps"] and not row["seeds"]["full_fallback_params"], i)
        r, d = 1.7, 1.7+s["gap"]
        dy = math.sqrt(r*r-d*d)
        signs = (-1., -1., 1., 1.)
        for j, speed in enumerate((r/dy, d/dy)):
            for sign, v in zip(signs, row["forward"][j], strict=True):
                native.append(math.dist(v, [0., sign*speed, 0.]))
            adjoint.append(abs(row["reverse"][j]+.47*speed))
        for pair, (j, step) in zip(row["pairs"], product((0, 1), errors), strict=True):
            require((pair["j"], pair["step"]) == (j, step), i)
            a, b = pair["ends"]
            require(all(e["valid"] and e["signature"] and e["layout"] for e in (a, b)), i)
            speed = (r, d)[j]/dy
            for key in ("fresh", "frozen"):
                errors[step].append(max(abs((x-y)/(2.*step*k*speed)-1.)
                                        for x, y, k in zip(a[key], b[key], signs, strict=True)))
    print("junctions forward", max(native), "reverse", max(adjoint),
          "relative central differences", {k: max(v) for k, v in errors.items()})
    require(len(rows) == 12 and len(native) == 88 and max(native+adjoint) < 1e-7, folder)
    require(max(errors[2.5e-8]) < 1e-6, folder)


def chords(folder):
    rows = read(folder, "rim")["rows"]
    residuals = []
    for q, case in zip(rows, product((-1e-5, -5e-5, -.0001, -.001, -.01), (False, True), (48, 128, 512)),
                       strict=True):
        s = q["spec"]
        require((s["gap"], s["reverse"], s["segments"]) == case and slots.valid(q["mesh"]), s)
        require(len(q["rings"]) == 2, s)
        for ring in q["rings"]:
            angles = ring["angles"]
            require(len(angles) == ring["count"] and angles == sorted(angles), case)
            prediction = [0., 0., 0.]
            for a, b in zip(angles, angles[1:]):
                if a[0] < 0. < b[0]:
                    continue
                delta = b[0]-a[0]
                require(0. <= delta < .1, case)
                sector = delta-math.sin(delta)
                factor = 5.*1.7**2*(1.-math.cos(delta))
                prediction[0] += 5.*1.7**2*sector
                prediction[1] += 17.*sector+factor*(b[1]-a[1])
                prediction[2] += factor*(b[2]-a[2])
            residuals.extend(abs(x-y) for x, y in zip(prediction, q["bias"], strict=True))
    print("arc deficit", len(rows), "peak mismatch", max(residuals))
    require(max(residuals) < 1e-8, folder)


def other_ops(folder):
    rows = read(folder, "ops")["rows"]
    closed, imports = set(), set()
    grid = product((5e-5, -1e-5, -.0001, -.001, -.01), (False, True), ("union", "overlap", "carve"))
    for q, case in zip(rows, grid, strict=True):
        gap, reverse, op = case
        require(tuple(q["spec"]) == case, case)
        common = 1200.-reference(min(gap, 0.))[0]
        tool = 6.*math.pi*1.7**2
        target = {"union": 1200.+tool-common, "overlap": common, "carve": tool-common}[op]
        require(abs(q["target"]-target) < 1e-9, case)
        if q.get("oriented"):
            require(slots.valid(q["mesh"]), case)
            closed.add(case)
        if "step" in q:
            obj = q["step"]
            require(obj["valid"] and obj["solids"] == (2 if gap > 0. and op == "carve" else 1), case)
            if abs(obj["volume"]/target-1.) < 1e-6:
                imports.add(case)
    print(folder.name, "other operations closed", len(closed), "STEP", len(imports))
    return closed, imports



def check(root, timing):
    before, trial, after = [root/k for k in ("before", "trial", "after")]
    for key, counts in (("contact", (5, 11, 5)), ("nearby", (24, 42, 6))):
        old, mid, new = [geometry(folder, key) for folder in (before, trial, after)]
        require((len(old[0]), len(new[0]), len(new[1])) == counts, key)
        require(old[0] <= new[0] and new == mid and old[1] == new[1], key)
        baseline, candidate, result = [read(folder, key)["rows"] for folder in (before, trial, after)]
        for i, (a, b, c) in enumerate(zip(baseline, candidate, result, strict=True)):
            require(a["spec"] == b["spec"] == c["spec"], i)
            if i in old[0] or c["spec"]["gap"] == 0.:
                require(a == c, (key, i))
            if c["spec"]["gap"] == 0.:
                require("error" in c and "rates" not in c, i)
            elif i not in new[0]:
                require("open boundary" in c["error"] and "rates" not in c and "mesh" not in c, i)
                require(not b["mesh"]["closed"], i)
            else:
                require(b == c, i)
    stations(after)
    chords(after)
    old_mesh, old_step = other_ops(before)
    new_mesh, new_step = other_ops(after)
    require(old_mesh <= new_mesh and old_step <= new_step, root)
    require(tuple(map(len, (old_mesh, old_step, new_mesh, new_step))) == (18, 15, 30, 25), root)
    valid = passing = 0
    records = read(after, "resolution")["rows"]
    grid = product((-1e-5, -5e-5, -.0001, -.001, -.1), (False, True),
                   (48, 96, 128, 192, 256, 384, 512, 768, 1024))
    for q, spec in zip(records, grid, strict=True):
        require((q["gap"], q["reverse"], q["segments"]) == spec, spec)
        if "error" in q:
            require(spec[:2] == (-.1, True) and "open boundary" in q["error"], spec)
            continue
        require(slots.valid(q["mesh"]), spec)
        valid += 1
        passing += abs(q["rates"][0]/reference(q["gap"])[1]-1.) < .01
    require((valid, passing) == (81, 40), root)
    print("resolution", valid, "valid,", passing, "slopes of", len(records))
    # Check every unchanged cohort against the previous checkpoint.
    for key in ("disk", "dshape", "clearance", "motion", "outer", "scale", "tilt", "threshold",
                "slot", "smotion", "pose", "edited", "edits", "local", "near", "micro", "sweep"):
        rows = [read(folder, key)["rows"] for folder in (before, trial, after)]
        for i, (a, b, c) in enumerate(zip(*rows, strict=True)):
            if key == "edits":
                for row in (a, b, c):
                    row.pop("reference")
            require(a == b == c, (key, i))
    disks(after, expected_refusals=())
    _, passed, _, errors, changes = measure_motion(after, expected_refusals=())
    require(len(passed) == 188 and not errors and len(changes) == 10, root)
    clearance(after, 14)
    scales(after, 48)
    if timing:
        for folder in (before, after):
            check_time(folder)
            check_time(root/"repeat"/folder.name)
            rows = read(folder, "paired")["rows"]
            require(len(rows) == 14*17 and all(r["error"] < 1e-7 for r in rows), folder)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("--skip-time", action="store_true")
    args = parser.parse_args()
    check(args.root, not args.skip_time)

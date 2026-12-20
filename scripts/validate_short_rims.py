"""Check short circular STEP trims, straight controls and unchanged native motion."""
import argparse
from collections import Counter
import math
from pathlib import Path

import numpy as np

from test_short_step_rims import check_rim
from validate_cap_replay import adjacent
from validate_chord_endpoint import check_step, error, read, require
from validate_chord_motion import step_caps
from validate_cylinder_fans import centers, cutoff, posed, replay, whole_mesh
from validate_weld_corners import audit, normals, solids


PATHS = ("direct", "retained")


def same_model(x, y, context):
    """Only STEP measurements can change between these builds."""
    require({k: v for k, v in x.items() if k not in PATHS}
            == {k: v for k, v in y.items() if k not in PATHS}, context)


def spans(root):
    old, new = (read(root/k, "spans")["rows"] for k in ("before", "after"))
    require(Counter(r["group"] for r in new) == {
        "stations": 6, "cutoff": 32, "posed": 48, "polygon": 12}, "span coverage")
    for path in PATHS:
        misses, volumes = Counter(), Counter()
        errors, distances = [], []
        for i, (a, b) in enumerate(zip(old, new, strict=True)):
            same_model(a, b, i)
            group = b["group"]
            x, y = a[path], b[path]
            for z in (x, y):
                require(z["valid"] and z["solids"] == 1 and z["volume"] > 0., i)
            errors.append(abs(y["volume"]/b["volume"]-1.))
            if group == "polygon":
                n = b["n"]
                require(a == b and y["edges"] == ["LINE"]*(3*n), i)
                require(y["kinds"] == {"PLANE": n+2}, i)
                continue
            check_step(b, b["volume"])
            distances.append(math.dist(y["centroid"], b["occt"]["centroid"]))
            if group in ("stations", "cutoff"):
                src = read(root/"after", group)["rows"][b["index"]]
                require(b["spec"] == src["spec"] and src["volume"] == b["volume"], i)
            if abs(x["volume"]/b["volume"]-1.) >= 1e-6:
                volumes[group] += 1
            if x["passed"]:
                check_rim(x["rim"], b["spec"])
            else:
                require(any(e["kind"] == "LINE" for e in x["rim"]), i)
                misses[group] += 1
            require(y["passed"], i)
            check_rim(y["rim"], b["spec"])
        require(misses == {"stations": 4, "cutoff": 28, "posed": 20}, misses)
        require(volumes == {"stations": 4, "cutoff": 16, "posed": 4}, volumes)
        require(max(errors) < 1e-6 and max(distances) < 1e-5, path)
        print(path, "former trim misses", misses, "volume misses", volumes,
              "new max relative error", max(errors), "max centroid distance", max(distances))


def caps(folder):
    errors = []
    for key, indices in (("step108", range(6, 12)), ("rims112", range(32))):
        rows = read(folder, key)["rows"]
        require([r["index"] for r in rows] == list(indices), key)
        for r in rows:
            require(abs(r["arc"]-r["length"]) < 1e-10, r["index"])
            require(len(r["caps"]) == 2, r["index"])
            errors.extend(abs(q-r["area"]) for q in r["caps"])
            for v in r["integrals"][1:]:
                require(abs(v["value"]/r["volume"]-1.) < 1e-6, r["index"])
    require(max(errors) < 1e-10, max(errors))
    print("max absolute cap error", max(errors))


def controls(root):
    old, new = root/"before", root/"after"
    for key in ("disk", "motion", "pose", "scale", "ops", "nearby", "moments", "precise", "tips",
                "strips", "repairs", "finer", "new", "edges", "singular", "normals", "motion108",
                "motion109", "motion110", "motion111", "planes", "planar110", "planar111", "full",
                "adjfull", "cutfull", "centers", "cutcenters", "posed", "self", "adjself", "cutself"):
        a, b = (read(d, key)["rows"] for d in (old, new))
        require(a and a == b, key)
    studies = {}
    for key in ("integrals", "extended", "endpoint", "contact"):
        a, b = (read(d, key)["rows"] for d in (old, new))
        for i, (x, y) in enumerate(zip(a, b, strict=True)):
            same_model(x, y, (key, i))
            if key == "contact" and "direct" in y:
                # The original nominal target ignores material beyond the wall.
                for path in PATHS:
                    z = y[path]
                    require(z["valid"] and z["solids"] == 1, i)
                    require(abs(z["volume"]/y["reference"]["volume"]-1.) < 1e-6, i)
            if "jacobian" not in y and key != "contact":
                require(x == y, (key, i))
        studies[key] = b
    refs = read(new, "precise")["rows"]
    require(len(refs) == 175, "moment coverage")
    for ref in refs:
        row = studies[ref["source"]][ref["index"]]
        jac = np.array(ref["jacobian"])
        require(error(row["jacobian"], jac) < 1e-6, ref)
        require(error(row["reverse"], jac @ [.2, -.5, .6, .1]) < 1e-6, ref)
        check_step(row, row["target"][0])
    step_caps(old)


def lower(root):
    """A second, disconnected boundary can vanish before STEP export."""
    trials = [read(root/k, "lower")["rows"] for k in ("before", "after")]
    src = read(root/"after", "chord")["rows"]
    expected = [i for i, r in enumerate(src) if r["offset"] < 0.]
    require(len(expected) == 24, "lower coverage")
    for rows in trials:
        require([r["index"] for r in rows] == expected, "lower indices")
    refused, collapsed, lines = [], [], []
    rates = []
    for a, b in zip(*trials, strict=True):
        i = b["index"]
        require(src[i]["spec"] == b["spec"], i)
        for key in ("spec", "occt", "points", "distance", "indices", "velocity", "gradient"):
            require(a.get(key) == b.get(key), (i, key))
        require(b["occt"]["valid"] and b["occt"]["error"] < 1e-6, i)
        require(abs(min(e["length"] for e in b["rim"])-b["length"]) < 1e-10, i)
        if "capture_error" in b:
            require("direct_error" in b and not src[i].get("valid"), i)
            refused.append(i)
            continue
        require(b["valid"] and b["direct"] == src[i]["direct"], i)
        if any(e["kind"] == "LINE" for e in a["trims"]):
            lines.append(i)
        require(all(e["kind"] == "CIRCLE" for e in b["trims"]), i)
        arc = [e for e in b["trims"] if all(p[1] < 0. for p in e["ends"])]
        if len(set(b["indices"])) == 1:
            require(not arc and max(b["step_distance"]) > 1e-6 and "moment_error" in b, i)
            require("inconsistent" in b["velocity_error"], i)
            collapsed.append(i)
            continue
        for z in (0., 10.*b["spec"]["scale"]):
            length = sum(e["length"] for e in arc if abs(e["ends"][0][2]-z) < 1e-8)
            require(abs(length-b["length"]) < 1e-8, i)
        require(max(*b["distance"], *b["step_distance"]) < 1e-8, i)
        require(error(b["gradient"], np.array(b["expected"])) < 1e-6, i)
        rates.append(error(b["velocity"], np.array(b["rates"])))
    require(len(refused) == 9 and collapsed == [6, 24, 42] and len(lines) == 7, "lower counts")
    require(len(rates) == 12 and max(rates) < 1e-7, "lower rates")
    print("lower branch, refused", refused, "collapsed", collapsed, "straight before", lines)



def check(root):
    old, new = root/"before", root/"after"
    spans(root)
    lower(root)
    caps(new)
    controls(root)
    accepted = solids(old, prior=False)
    status = audit(old, accepted, prior=False)
    adjacent(old, accepted, status)
    cutoff(old, accepted)
    require(Counter(status.values()) == {
        "ok": 449, "frozen": 11, "layout or geometry": 11, "velocity": 3}, "endpoint coverage")
    normals(new, status, (("planes", 170, 680, 677), ("planar110", 96, 368, 363),
                          ("planar111", 96, 384, 384)))
    updated, changed = {}, Counter()
    for group in sorted({k[0] for k in accepted}):
        a, b = (read(d, group)["rows"] for d in (old, new))
        for i, (x, y) in enumerate(zip(a, b, strict=True)):
            key = group, i
            if key not in accepted:
                require(x == y, key)
                continue
            same_model(x, y, key)
            if x != y:
                changed[group] += 1
            check_step(y, y["volume"])
            updated[key] = y
    require(len(updated) == 640, "STEP coverage")
    print("changed STEP measurements", changed)
    for path in PATHS:
        values = [abs(r[path]["volume"]/r["volume"]-1.) for r in updated.values()]
        distances = [math.dist(r[path]["centroid"], r["occt"]["centroid"]) for r in updated.values()]
        print(path, "640 pass, max relative", max(values), "max centroid", max(distances))
    replay(new, updated)
    whole_mesh(new, updated)
    affected = {(r["group"], r["index"]) for key in ("centers", "cutcenters")
                for r in read(old, key)["rows"] if r.get("fans")}
    centers(new, affected)
    posed(new)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)

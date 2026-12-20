"""Check the cap-split regression archive and its expanded placement study."""
import argparse
from itertools import product
import math
from pathlib import Path

import numpy as np

from validate_slot_incidence import read, require, slots
from validate_trimmed_moments import cases
from validate_wall_crossings import geometry


def error(actual, ref):
    return float(np.max(abs(np.asarray(actual)-ref)/np.maximum(1., abs(ref))))


def solids(folder, *, partial_gaps=False):
    records = iter(read(folder/"after", "precise")["rows"])
    for key, size in (("integrals", 104), ("extended", 90)):
        rows = read(folder/"after", key)["rows"]
        require(len(rows) == size, key)
        if key == "integrals":
            old = read(folder/"before", key)["rows"]
            for (group, s), a, b in zip(cases(), old, rows, strict=True):
                require(s == a["spec"] == b["spec"] and group == a["group"] == b["group"], s)
                if group == "reject":
                    require("error" in b and "moments" not in b, s)
                else:
                    require("error" not in b, s)
                if a != b:
                    if partial_gaps:
                        require(s["gap"] == 0. and "nonmanifold" in b["error"], s)
                    else:
                        require("open boundary" in a["error"] and "moments" in b, s)
            require(sum(a != b for a, b in zip(old, rows, strict=True)) == (1 if partial_gaps else 7), key)
        else:
            old, new = (read(folder/d, "edges")["rows"] for d in ("before", "after"))
            require(sum(r.get("valid", False) for r in old) == (62 if partial_gaps else 26), key)
            for a, b, c in zip(old, new, rows, strict=True):
                require(a["spec"] == b["spec"] == c["spec"], c["spec"])
                if partial_gaps and b["spec"]["gap"] == 0.:
                    require("error" in b and "mesh" not in b, b)
                else:
                    require(a == b or "error" in a and b["valid"], c["spec"])
                require(("jacobian" in c) == b.get("valid", False), c["spec"])
                if b.get("valid"):
                    require(slots.valid(b["mesh"]), c["spec"])
                    require(error(b["gradient"], np.asarray(c["jacobian"])[:2, 0]) < 1e-6, c["spec"])
        jac, rev, naive, values = [], [], [], []
        checks = {k: [] for k in ("occt", "direct", "retained")}
        for i, row in enumerate(rows):
            if row["group"] == "reject":
                require("error" in row and "moments" not in row, i)
                continue
            target = np.array(row["target"])
            for method in checks:
                if method != "occt" and "moments" not in row:
                    continue
                z = row[method]
                dv = abs(z["volume"]/target[0]-1.)
                dc = math.dist(z["centroid"], target[1:]/target[0])
                require(z["valid"] and z["solids"] == 1 and dv < 1e-6 and dc < 1e-5, (key, i, method))
                checks[method].append((dv, dc))
            if "moments" not in row:
                require("error" in row, i)
                continue
            require("error" not in row and row["moments"] == row["fine"], i)
            require(row["stats"]["local_probe_steps"] == row["stats"]["full_fallback_params"] == 0, i)
            p = next(records)
            require((key, i) == (p["source"], p["index"]), i)
            ref = np.array(p["jacobian"])
            require(ref.shape == (8, 4), i)
            values.append(error(row["moments"], target))
            jac.append(error(row["jacobian"], ref))
            naive.append(error(np.asarray(row["expected"]).T, ref))
            rev.append(error(row["reverse"], ref @ [.2, -.5, .6, .1]))
        require(len(jac) == (98 if key == "integrals" else (71 if partial_gaps else 62)), key)
        require(max(values+jac+rev) < 1e-6, key)
        print(key, "passed", len(jac), "max scaled value, Jacobian, adjoint", max(values), max(jac), max(rev))
        print("float64 reference misses", sum(x >= 1e-6 for x in naive), "max", max(naive))
        for method, trials in checks.items():
            print(method, len(trials), "max volume and centroid errors", *map(max, zip(*trials)))
    require(next(records, None) is None, "extra references")


def motion(folder, *, recovered=False):
    steps = (1e-7, 5e-8, 2.5e-8, 1.25e-8, 6.25e-9)
    if recovered:
        steps = steps[:3]
    largest = {h: [0., 0.] for h in steps}
    native, adjoint = [], []
    groups = [("new", steps)] if recovered else [("repairs", steps[:3]), ("finer", steps[3:])]
    for key, hs in groups:
        rows = read(folder, key)["rows"]
        require(len(rows) == (9 if recovered else 7), key)
        for row in rows:
            s = row["spec"]
            require(slots.valid(row["mesh"]) and max(row["junctions"]) < 1e-8, s)
            require(row["seeds"]["local_probe_steps"] == row["seeds"]["full_fallback_params"] == 0, s)
            # Match the actual two floating-point parameters at capture.
            r, wall = 1.7*s["scale"], 12.*s["scale"]
            d = wall-(wall-r-s["gap"])
            dy = math.sqrt(r*r-d*d)
            speed = np.array([r, d])/dy
            signs = np.array([-1., -1., 1., 1.])
            expected = speed[:, None]*signs
            target = np.zeros((2, 4, 3))
            target[:, :, 1] = expected
            native.append(abs(np.array(row["forward"])-target).max())
            adjoint.append(abs(np.array(row["reverse"])+.47*speed).max())
            for q, (j, h) in zip(row["pairs"], product((0, 1), hs), strict=True):
                require((q["j"], q["step"]) == (j, h), s)
                a, b = q["ends"]
                require(all(e["layout"] and e["signature"] and e["valid"] for e in (a, b)), s)
                for i, kind in enumerate(("fresh", "frozen")):
                    observed = (np.array(a[kind])-b[kind])/(2*h)
                    largest[h][i] = max(largest[h][i], float(abs(observed/expected[j]-1.).max()))
    print("max forward and transpose", max(native), max(adjoint), "central differences", largest)
    require(max(native+adjoint) < 1e-7 and max(largest[steps[-1]]) < 1e-6, "motion")


def check(folder):
    for key, changed in (("disk", []), ("motion", []), ("pose", []), ("scale", []), ("ops", []),
                         ("strips", [11]), ("contact", [13]), ("nearby", [0, 1, 16, 17, 32, 33])):
        a, b = (read(folder/d, key)["rows"] for d in ("before", "after"))
        require([i for i, pair in enumerate(zip(a, b, strict=True)) if pair[0] != pair[1]] == changed, key)
        print(key, len(a)-len(changed), "unchanged")
    for key, count in (("contact", 12), ("nearby", 48)):
        valid, _ = geometry(folder/"after", key)
        require(len(valid) == count, key)
    motion(folder/"after")
    solids(folder)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)

"""Replay the near-cylinder derivative experiment and report incomplete checks."""
import argparse
from collections import Counter
import math
from pathlib import Path

import numpy as np

from validate_chord_endpoint import check_step, endpoints, error, read, require, slots, smooth
from validate_chord_motion import step_caps


def controls(root):
    old, new = root/"before", root/"after"
    for key in ("disk", "motion", "pose", "scale", "ops", "strips", "contact", "nearby", "moments",
                "repairs", "finer", "new", "edges", "integrals", "extended", "endpoint", "precise",
                "chord", "extra", "stations", "threshold", "step108", "singular"):
        a, b = (read(d, key)["rows"] for d in (old, new))
        require(a and a == b, key)
        print(key, len(b), "unchanged")
    studies = {k: read(new, k)["rows"] for k in ("integrals", "extended", "endpoint")}
    refs = read(new, "precise")["rows"]
    require(len(refs) == 175, "Jacobian coverage")
    for ref in refs:
        row = studies[ref["source"]][ref["index"]]
        jac = np.array(ref["jacobian"])
        require(error(row["jacobian"], jac) < 1e-6, ref)
        require(error(row["reverse"], jac @ [.2, -.5, .6, .1]) < 1e-6, ref)
        check_step(row, row["target"][0])
    step_caps(new)


def solids(folder):
    accepted = {}
    for key, count, active, ngrad, misses in (
        ("chord", 54, 45, 40, []), ("extra", 120, 115, 115, []),
        ("stations", 72, 72, 72, [6, 7, 8, 10]),
        ("threshold", 120, 120, 105, [2, 12, 14, 16, 24, 26, 28, 38]),
    ):
        rows = read(folder, key)["rows"]
        require(len(rows) == count and sum("gradient" in r for r in rows) == ngrad, key)
        require(sum(bool(r.get("valid")) for r in rows) == active, key)
        for i, r in enumerate(rows):
            if not r.get("valid"):
                require("error" in r and "mesh" not in r and r["offset"] != 0., i)
                continue
            accepted[key, i] = r
            require(slots.valid(r["mesh"]), i)
            if "gradient" in r:
                require(error(r["gradient"], np.array(r["expected"])) < 1e-6, i)
                require(abs(r["moments"][0]/r["volume"]-1.) < 1e-6, i)
            ref = r["occt"]
            require(ref["valid"] and ref["solids"] == 1 and ref["error"] < 1e-6, i)
            for path in ("direct", "retained"):
                z = r[path]
                require(z["valid"] and z["solids"] == 1 and z["volume"] > 0., (key, i))
                require(math.dist(z["centroid"], ref["centroid"]) < 1e-5, i)
                require((abs(z["volume"]/r["volume"]-1.) >= 1e-6) == (i in misses), (key, i, z))
        print(key, "STEP volume misses on each path", misses)
    exact = read(folder, "singular")["rows"]
    require(len(exact) == 70 and {(r["group"], r["index"]) for r in exact}
            == {k for k, r in accepted.items() if r["offset"] == 0.}, "exact contacts")
    for r in exact:
        src = accepted[r["group"], r["index"]]
        require(r["spec"] == src["spec"] and r["distance"] < 1e-8, r)
        require(r["solid"] == src["gradient"], r)
        for k in ("0", "1", "reverse"):
            require(k not in r and "inconsistent" in r[k+"_error"], r)
    return accepted


def fresh(row):
    """Measure geometric endpoints even if sampling changes the vertex indices."""
    upper, chord = endpoints(row["spec"])
    lower = -upper if row["offset"] < 0. else chord
    velocity = np.stack([lower, lower, upper, upper], axis=1)
    rates = []
    for a, b in zip(row["edits"][::2], row["edits"][1::2], strict=True):
        j, h = b["j"], b["step"]
        require(j == a["j"] and h == -a["step"] and h > 0., (j, h))
        require(all(e["valid"] and max(e["distance"]) < 1e-8 for e in (a, b)), row["index"])
        rates.append(error((np.array(b["fresh"])-a["fresh"])/(2*h), velocity[j]))
    return max(rates)


def audit(folder, accepted):
    records = read(folder, "motion108")["rows"] + read(folder, "motion109")["rows"]
    require(len(records) == len(accepted) == 352, "motion count")
    require({(x["group"], x["index"]) for x in records} == set(accepted), "motion coverage")
    result = {}
    for key in ("chord", "extra", "stations", "threshold"):
        errors, one_sided, status, misses = [], 0, {}, []
        for r in records:
            if r["group"] != key:
                continue
            i = r["index"]
            base = accepted[key, i]
            require(r["spec"] == base["spec"] and r["offset"] == base["offset"], i)
            require(len(r["caps"]) == 2 and len(r["edits"]) == 12, i)
            require(r["seeds"]["local_probe_steps"] == r["seeds"]["full_fallback_params"] == 0, i)
            for cap in r["caps"]:
                require(cap["loop"] and cap["oriented"] and abs(cap["area_error"]) < 1e-3, i)
            if max(max(c["distance"]) for c in r["caps"]) >= 1e-8:
                misses.append(i)
            if r["offset"] == 0.:
                require(i not in misses, i)
                for e in r["edits"]:
                    if "volume" in e:
                        require(e["valid"] and not e["layout"] and max(e["distance"]) < 1e-8, i)
                        require(abs(e["volume"]/e["volume_target"]-1.) < 1e-9, i)
                        one_sided += 1
                    else:
                        require("error" in e, i)
                continue
            reason, rates = smooth(r, base)
            require(reason in ("ok", "velocity", "layout or geometry", "frozen"), (key, i, reason))
            if reason == "velocity":
                require("implicit vertex system inconsistent" in r["velocity_error"], i)
            else:
                require(i not in misses and "gradient" in base and max(rates[:2]) < 1e-7, i)
                errors.extend([fresh(r), *rates])
            result[key, i] = reason
            status.setdefault(reason, []).append(i)
        require(max(errors) < 1e-6, key)
        print(folder.name, key, "passed", len(status.pop("ok", [])), "others", status,
              "max scaled", max(errors), "misplaced", misses, "one-sided", one_sided)
        require(one_sided == {"chord": 68, "extra": 424, "stations": 0, "threshold": 253}[key], key)
    return result


def normals(folder, outcomes):
    rows = read(folder, "planes")["rows"]
    require(len(rows) == 170, "normal count")
    counts = Counter()
    for r in rows:
        ref = np.array(r["target"])
        require(error(r["actual"], ref) < 1e-8 and len(set(r["loc"])) == 6, r["index"])
        if outcomes[r["group"], r["index"]] == "velocity":
            require("inconsistent" in r["reverse_error"], r["index"])
        else:
            require(max(map(abs, r["reverse"])) < 1e-8, r["index"])
            counts["reverse"] += 1
        for e in r["edits"]:
            require(error(e["frozen"], ref) < 1e-8, r["index"])
            counts["frozen"] += 1
            if e["layout"]:
                require(error(e["fresh"], ref) < 1e-8, r["index"])
                counts["fresh"] += 1
    print(folder.name, "normal checks", dict(counts))
    require(counts["frozen"] == 680 and counts["fresh"] == 677, counts)


def check(root):
    controls(root)
    accepted = solids(root/"after")
    before, after = (audit(root/key, accepted) for key in ("before", "after"))
    for d, outcomes in (("before", before), ("after", after)):
        normals(root/d, outcomes)
    changed = [k for k, v in after.items() if v != before[k]]
    print("recovered native derivatives", len(changed), "after", Counter(after.values()))
    require(len(changed) == 46 and all(before[k] == "velocity" for k in changed), changed)
    require(Counter(after.values()) == {"ok": 255, "velocity": 20, "frozen": 2, "layout or geometry": 5},
            "coverage")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)

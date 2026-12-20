"""Check geometry, STEP, local motion and full replay for the planar weld study."""
import argparse
from collections import Counter
import math
from pathlib import Path

import numpy as np

from validate_chord_endpoint import check_step, error, read, require, slots, smooth
from validate_chord_motion import step_caps
from validate_corner_incidence import fresh


def controls(root, *, check_edges=True):
    old, new = root/"before", root/"after"
    for key in ("disk", "motion", "pose", "scale", "ops", "strips", "contact", "nearby", "moments",
                "repairs", "finer", "new", "edges", "integrals", "extended", "endpoint", "precise",
                "extra", "stations", "step108", "singular", "normals"):
        if key == "edges" and not check_edges:
            continue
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


def solids(folder, *, prior):
    accepted = {}
    for key, count, active, ngrad, misses in (
        ("chord", 54, 45, 40 if prior else 42, []), ("extra", 120, 115, 115, []),
        ("stations", 72, 72, 72, [6, 7, 8, 10]),
        ("threshold", 120, 120, 105 if prior else 120, [2, 12, 14, 16, 24, 26, 28, 38] if prior else []),
        ("more", 96, 96, 73 if prior else 96, [0, 2, 4, 8, 10, 16, 24, 32] if prior else []),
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
                miss = math.dist(z["centroid"], ref["centroid"]) >= 1e-5
                require(miss == (prior and key == "more" and i == 4), (key, i, path))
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


def audit(folder, accepted, *, prior):
    records = [r for k in ("motion108", "motion109", "motion110") for r in read(folder, k)["rows"]]
    require(len(records) == len(accepted) == 448, "motion count")
    require({(x["group"], x["index"]) for x in records} == set(accepted), "motion coverage")
    result = {}
    for key in ("chord", "extra", "stations", "threshold", "more"):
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
                for e in r["edits"]:
                    if "frozen" in e:
                        require(math.dist(e["frozen"], e["target"]) < 1e-8, (key, i))
                    if not prior:
                        require(abs(e["volume"]/e["volume_target"]-1.) < 1e-9, (key, i))
                errors.extend(rates)
                # Two previously captured programs have displaced points on some edits.
                if prior and key == "more" and i in (40, 90):
                    require(reason == "frozen" and any(max(e["distance"]) >= 1e-8 for e in r["edits"]), i)
                else:
                    errors.append(fresh(r))
            result[key, i] = reason
            status.setdefault(reason, []).append(i)
        if not prior:
            require(misses == ([42] if key == "chord" else []), (key, misses))
        require(max(errors) < 1e-6, key)
        print(folder.name, key, "passed", len(status.pop("ok", [])), "others", status,
              "max scaled", max(errors), "misplaced", misses, "one-sided", one_sided)
        require(one_sided == {"chord": 68, "extra": 424, "stations": 0, "threshold": 253, "more": 0}[key], key)
    return result


def normals(folder, outcomes, counts_by_file=(("planes", 170, 680, 677), ("planar110", 96, 336, 363))):
    for key, n, frozen, rebuilt in counts_by_file:
        rows = read(folder, key)["rows"]
        require(len(rows) == len({(r["group"], r["index"]) for r in rows}) == n, key)
        counts = Counter()
        for r in rows:
            ref = np.array(r["target"])
            require(error(r["actual"], ref) < 1e-8 and len(set(r["loc"])) == 6, r["index"])
            if outcomes[r["group"], r["index"]] == "velocity":
                require("inconsistent" in r["reverse_error"], r["index"])
            else:
                require(max(map(abs, r["reverse"])) < 1e-8, r["index"])
                counts["reverse"] += 1
            require(len(r["edits"]) == 4, r["index"])
            for e in r["edits"]:
                if "frozen" in e:
                    require(error(e["frozen"], ref) < 1e-8, r["index"])
                    counts["frozen"] += 1
                else:
                    require("error" in e, r["index"])
                if e["layout"]:
                    require(error(e["fresh"], ref) < 1e-8, r["index"])
                    counts["fresh"] += 1
        print(folder.name, key, "normal checks", dict(counts))
        require(counts["frozen"] == frozen and counts["fresh"] == rebuilt, counts)


def replay(folder, accepted):
    rows = read(folder, "self")["rows"]
    ids = {(r["group"], r["index"]) for r in rows}
    require(len(rows) == len(ids) and ids == set(accepted), "unedited replay")
    failed = set()
    for r in rows:
        k = r["group"], r["index"]
        require(r["spec"] == accepted[k]["spec"], k)
        if "position_error" in r:
            require(all("correspondence" in r[q+"_error"] for q in ("position", "normal")), k)
            failed.add(k)
        else:
            require(max(r["position"], r["normal"]) < 1e-8, k)
    require(failed == {("more", i) for i in (30, 31, 32, 33, 34, 35, 58, 59)}, failed)
    print(folder.name, "unedited replay", len(rows)-len(failed), "passed", len(failed), "refused")


def check(root):
    controls(root)
    results = []
    for folder in (root/"before", root/"after"):
        prior = folder.name == "before"
        accepted = solids(folder, prior=prior)
        status = audit(folder, accepted, prior=prior)
        normals(folder, status)
        replay(folder, accepted)
        print(folder.name, Counter(status.values()))
        results.append((accepted, status))
    (old, a), (new, b) = results
    require(old.keys() == new.keys() and a.keys() == b.keys(), "coverage")
    recovered = {k for k in a if a[k] == "velocity" and b[k] != "velocity"}
    for k in old:
        if k in recovered:
            require(old[k]["spec"] == new[k]["spec"] and old[k]["offset"] == new[k]["offset"] > 0., k)
            require("gradient" in new[k] and "gradient" not in old[k], k)
        else:
            require(old[k] == new[k] and a.get(k) == b.get(k), k)
    print("recovered", len(recovered), Counter(b[k] for k in recovered))
    require(len(recovered) == 40 and sum(b[k] == "ok" for k in recovered) == 38, recovered)
    require(Counter(b.values()) == {"ok": 349, "velocity": 3, "frozen": 19, "layout or geometry": 7},
            "coverage")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)

"""Audit close planar corners, mesh replay, and the continuous solid controls."""
import argparse
import math
from collections import Counter
from pathlib import Path

import numpy as np

from validate_chord_endpoint import check_step, error, read, require, slots, smooth


def geometry(folder):
    before, after = folder/"before", folder/"after"
    for key in ("disk", "motion", "pose", "scale", "ops", "strips", "contact", "nearby", "moments",
                "repairs", "finer", "new", "edges", "integrals", "extended", "endpoint", "precise"):
        a, b = (read(d, key)["rows"] for d in (before, after))
        require(a and a == b, key)
        print(key, len(b), "unchanged")
    solids = {key: read(after, key)["rows"] for key in ("integrals", "extended", "endpoint")}
    refs = read(after, "precise")["rows"]
    require(len(refs) == 175, "precision")
    for ref in refs:
        row = solids[ref["source"]][ref["index"]]
        jac = np.array(ref["jacobian"])
        require(error(row["jacobian"], jac) < 1e-6, ref)
        require(error(row["reverse"], jac @ [.2, -.5, .6, .1]) < 1e-6, ref)
        check_step(row, row["target"][0])

    accepted = {}
    for key, count, success, changed in (("chord", 54, 45, 6), ("extra", 120, 115, 0),
                                         ("stations", 72, 72, 48)):
        a, b = (read(d, key)["rows"] for d in (before, after))
        require(len(a) == len(b) == count, key)
        changes = []
        for i, (old, row) in enumerate(zip(a, b, strict=True)):
            if old != row:
                require(old["valid"] and row["valid"] and row["offset"] > 0., (key, i))
                require(dict(row, mesh=old["mesh"]) == old, (key, i))
                changes.append(i)
            if not row.get("valid"):
                require("error" in row and "mesh" not in row and row["offset"] != 0., (key, i))
                continue
            accepted[key, i] = row
            require(slots.valid(row["mesh"]), (key, i))
            if key == "stations" and i in (6, 7, 8, 10):
                # Track known export misses explicitly. Both paths missed
                # before the mesh change, while the OCCT rebuild passed.
                ref = row["occt"]
                require(ref["valid"] and ref["solids"] == 1 and ref["error"] < 1e-6, i)
                for path in ("direct", "retained"):
                    shape = row[path]
                    require(shape["valid"] and shape["solids"] == 1, i)
                    require(abs(shape["volume"]/row["volume"]-1.) >= 1e-6, i)
                    require(math.dist(shape["centroid"], ref["centroid"]) < 1e-5, i)
                    print("STEP miss", key, i, path, shape["error"])
            else:
                check_step(row, row["volume"])
            if "gradient" in row:
                require(error(row["gradient"], np.array(row["expected"])) < 1e-6, (key, i))
                require(abs(row["moments"][0]/row["volume"]-1.) < 1e-6, (key, i))
            else:
                require(key == "chord" and i in (6, 10, 24, 28, 42), (key, i))
        require(sum(k == key for k, _ in accepted) == success and len(changes) == changed, key)
        print(key, success, "meshes,", len(changes), "changed")
    return accepted


def motion(folder, accepted):
    rows = read(folder, "motion108")["rows"]
    require(len(rows) == len(accepted) and {(r["group"], r["index"]) for r in rows} == set(accepted), "coverage")
    outcomes = {}
    for key in ("chord", "extra", "stations"):
        errors, distances, sided = [], [], []
        status = Counter()
        for r in rows:
            if r["group"] != key:
                continue
            i = r["index"]
            base = accepted[key, i]
            require(r["offset"] == base["offset"] and r["spec"] == base["spec"], (key, i))
            require(len(r["caps"]) == 2 and len(r["edits"]) == 12, (key, i))
            require(r["seeds"]["local_probe_steps"] == r["seeds"]["full_fallback_params"] == 0, i)
            for c in r["caps"]:
                require(c["loop"] and c["oriented"] and c["residual"] < 1e-8 and abs(c["area_error"]) < 1e-3, i)
            miss = max(max(c["distance"]) for c in r["caps"])
            distances.append(miss)
            if r["offset"] == 0.:
                require(miss < 1e-8, i)
                for e in r["edits"]:
                    if "volume" in e:
                        require(e["valid"] and not e["layout"] and max(e["distance"]) < 1e-8, i)
                        require(abs(e["volume"]/e["volume_target"]-1.) < 1e-9, i)
                        sided.append(e)
                    else:
                        require("error" in e, i)
                continue
            reason, rates = smooth(r, base)
            outcomes[key, i] = reason
            status[reason] += 1
            if reason == "ok":
                require(miss < 1e-8, (key, i))
                errors.extend(rates)
            if reason == "velocity":
                require("implicit vertex system inconsistent" in r["velocity_error"], (key, i))
        print(folder.name, key, dict(status), "max scaled error of passes", max(errors),
              "endpoint misses", sum(d >= 1e-8 for d in distances), "max mm", max(distances),
              "successful one-sided edits", len(sided))
        require(len(sided) == {"chord": 68, "extra": 424, "stations": 0}[key], key)
    return outcomes


def normals(folder):
    rows = read(folder, "normals")["rows"]
    require(len(rows) == 74, "normals")
    reverse, frozen = [], 0
    for r in rows:
        ref = np.array(r["target"])
        require(error(r["actual"], ref) < 1e-8 and len(set(r["loc"])) == 6, r["index"])
        if "reverse" in r:
            reverse.append(max(map(abs, r["reverse"])))
        else:
            require("reverse_error" in r and r["group"] == "stations" and r["index"] in (24, 25, 48, 49), r)
        require(len(r["edits"]) == 4, r["index"])
        for e in r["edits"]:
            require(e["layout"] and error(e["fresh"], ref) < 1e-8, e)
            if "frozen" in e:
                require(error(e["frozen"], ref) < 1e-8, e)
                frozen += 1
            else:
                require("error" in e, e)
    print(folder.name, "normal replay", frozen, "reverse", len(reverse), "max", max(reverse))
    require(len(reverse) == 70 and max(reverse) < 1e-8, "normals")
    return frozen


def step_caps(folder):
    rows = read(folder, "step108")["rows"]
    stations = read(folder, "stations")["rows"]
    require([r["index"] for r in rows] == list(range(6, 12)), "STEP probes")
    for r in rows:
        i = r["index"]
        radius = 1.7*stations[i]["spec"]["scale"]
        require(abs(r["arc"]-r["length"]) < 1e-10, i)
        require(abs(r["integrals"][1]["value"]-r["integrals"][2]["value"]) < 1e-10, i)
        # The short spans on this cap occupy three consecutive edges
        # of the circular trim. Compare the missing circular segments
        # with the measured excess area of the remaining material.
        for z, area in zip((0., 10.*stations[i]["spec"]["scale"]), r["caps"], strict=True):
            cap = [f for f in r["faces"] if max(abs(q-z) for q in f["z"]) < 1e-5]
            spans = [l for f in cap for kind, l in f["edges"] if kind == "LINE" and .02 < l < .1]
            angles = [2.*math.asin(l/(2.*radius)) for l in spans]
            delta = sum(a-math.sin(a) for a in angles)*radius**2/2.
            require(len(spans) == (0 if i in (9, 11) else 3), i)
            require(abs(area-r["area"]-delta) < 1e-10, (i, z, area, delta))
        print("station", i, "excess cap area", delta)


def check(folder):
    accepted = geometry(folder)
    step_caps(folder/"after")
    a, b = (motion(folder/d, accepted) for d in ("before", "after"))
    require(Counter(a.values()) == {"ok": 127, "rate": 46, "velocity": 13}, "baseline")
    require(Counter(b.values()) == {"ok": 173, "velocity": 13}, "current")
    require(all(b[k] == ("ok" if v == "rate" else v) for k, v in a.items()), "regression")
    require((normals(folder/"before"), normals(folder/"after")) == (96, 296), "normal counts")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)

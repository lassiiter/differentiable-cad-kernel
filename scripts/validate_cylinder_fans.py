"""Check moving cylindrical fan derivatives against fresh meshes and rim projections."""
import argparse
from collections import Counter
import math
from pathlib import Path

import numpy as np

from validate_cap_replay import adjacent
from validate_chord_endpoint import check_step, error, read, require, slots
from validate_chord_motion import step_caps
from validate_weld_corners import audit, normals, solids


def controls(root):
    old, new = root/"before", root/"after"
    for key in ("disk", "motion", "pose", "scale", "ops", "nearby", "moments", "integrals",
                "extended", "endpoint", "precise", "step108", "rims112", "singular", "normals", "tips"):
        a, b = (read(d, key)["rows"] for d in (old, new))
        require(a and a == b, key)
    for key in ("strips", "contact", "repairs", "finer", "new"):
        a, b = (read(d, key)["rows"] for d in (old, new))
        for i, (x, y) in enumerate(zip(a, b, strict=True)):
            if x == y:
                continue
            require(max(abs(u-v) for u, v in zip(x["rates"], y["rates"], strict=True)) < 1e-7, (key, i))
            for pair, other in zip(x.get("pairs", []), y.get("pairs", []), strict=True):
                for u, v in zip(pair["ends"], other["ends"], strict=True):
                    require(abs(u["volume"]-v["volume"]) < 1e-9, (key, i))
                    u["volume"] = v["volume"]
            if x["mesh"] != y["mesh"]:
                mesh_change(x["mesh"], y["mesh"])
                x["mesh"] = y["mesh"]
            require(dict(x, rates=y["rates"]) == y, (key, i))
    tips = read(new, "tips")["rows"]
    require([r["index"] for r in tips] == [8, 9, 10, 11], "tip coverage")
    for r in tips:
        require(max(r["distance"]) < 1e-8, r["index"])
        for e in r["edits"]:
            require(max(e["native"], e["reverse"]) < 1e-7, r["index"])
            require(max(e["frozen"], e["fresh"]) < 1e-6, r["index"])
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



def rim_spans(folder, rows):
    probes = read(folder, "rims112")["rows"]
    require([r["index"] for r in probes] == list(range(32)), "small STEP coverage")
    residuals = []
    for i, r in enumerate(probes):
        spec = rows[i]["spec"]
        scale = spec["scale"]
        radius = 1.7*scale
        center = [10.3*scale-spec["gap"], 5.*scale+spec["shift"]]
        require(r["volume"] == rows[i]["volume"] and abs(r["arc"]-r["length"]) < 1e-10, i)
        require(abs(r["integrals"][1]["value"]-r["integrals"][2]["value"]) < 1e-10, i)
        for z, area in zip((0., 10.*scale), r["caps"], strict=True):
            # Internal edges between coplanar cap pieces can occur twice.
            # Use only actual horizontal trims of the cylindrical wall.
            lines = [e for e in r["rim"] if e["kind"] == "LINE" and abs(e["ends"][0][2]-z) < 1e-8]
            require(len(lines) == (0 if i < 4 else 3 if i < 16 else 2 if i < 28 else 1), i)
            for e in lines:
                for p in e["ends"]:
                    require(abs(math.dist(p[:2], center)-radius) < 1e-8, i)
            angles = [2*math.asin(e["length"]/(2*radius)) for e in lines]
            delta = radius**2*sum(a-math.sin(a) for a in angles)/2.
            residuals.append(abs(area-r["area"]-delta))
    require(max(residuals) < 1e-10, max(residuals))
    print(folder.name, "max unexplained cap area", max(residuals))



def cutoff(folder, accepted):
    rows = read(folder, "cutoff")["rows"]
    require(len(rows) == 96, "cutoff coverage")
    rim_spans(folder, rows)
    for i, r in enumerate(rows):
        require(r["valid"] and slots.valid(r["mesh"]), i)
        require(error(r["gradient"], np.array(r["expected"])) < 1e-6, i)
        require(abs(r["moments"][0]/r["volume"]-1.) < 1e-6, i)
        ref = r["occt"]
        require(ref["valid"] and ref["solids"] == 1 and ref["error"] < 1e-6, i)
        for path in ("direct", "retained"):
            z = r[path]
            require(z["valid"] and z["solids"] == 1 and z["volume"] > 0., (path, i))
            require(math.dist(z["centroid"], ref["centroid"]) < 1e-5, (path, i))
            require((abs(z["volume"]/r["volume"]-1.) >= 1e-6) == (4 <= i <= 19), (path, i))
        accepted["cutoff", i] = r
    print(folder.name, "cutoff STEP misses on both paths", list(range(4, 20)))


def replay(folder, accepted):
    seen, errors = set(), []
    for key in ("self", "adjself", "cutself"):
        for r in read(folder, key)["rows"]:
            k = r["group"], r["index"]
            require(k not in seen and r["spec"] == accepted[k]["spec"], k)
            seen.add(k)
            errors.extend([r["normal"], r["position"]])
    require(seen == set(accepted) and len(seen) == 640 and max(errors) < 1e-8, "unedited replay")
    print(folder.name, "unedited positions and normals", len(seen), "max error", max(errors))


def whole_mesh(folder, accepted, *, complete=False):
    """Separate whole-mesh correspondence from agreement at a few endpoints."""
    previous = folder.name == "before"
    stable, partial, hidden = set(), set(), set()
    frozen, rebuilt, full = [], [], []
    for source, key in (("full", "more"), ("adjfull", "adjacent"), ("cutfull", "cutoff")):
        rows = read(folder, source)["rows"]
        require(len(rows) == 96, source)
        for i, r in enumerate(rows):
            k = key, i
            require(k == (r["group"], r["index"]) and r["spec"] == accepted[k]["spec"], k)
            require([e["j"] for e in r["edits"]] == [0, 1], k)
            require(max(r["distance"]) < 1e-8, k)
            for e in r["edits"]:
                require(max(e["end"], e["reverse"]) < 1e-7, k)
                if e["layout"]:
                    rebuilt.append(e["worst"])
                    require(e["tip_fd"] < 1e-6, k)
                    if e["bad"]:
                        require(e["bad"] == 1 and e["worst"] > 1e-6, k)
                        require(abs(e["point"][2]-5.*r["spec"]["scale"]) < 1e-5, k)
                        hidden.add(k)
                    else:
                        require(e["worst"] <= 1e-6, k)
                else:
                    partial.add(k)
                if "frozen" in e:
                    require(max(e["frozen"], e["tip_replay"]) < 1e-6, k)
                    frozen.append(e["frozen"])
                else:
                    require("replay_error" in e, k)
            if k not in partial:
                stable.add(k)
                if k not in hidden and all("frozen" in e for e in r["edits"]):
                    full.append(k)
    print(folder.name, "whole mesh, two stable edits", len(stable), "both pass", len(full),
          "wall differences", len(hidden))
    print("frozen", len(frozen), "max", max(frozen), "fresh", len(rebuilt), "max", max(rebuilt))
    expected = (288, 0, 288) if complete else (277, 158 if previous else 0, 119 if previous else 277)
    require((len(stable), len(hidden), len(full)) == expected, "mesh coverage")
    require((len(frozen), len(rebuilt)) == ((576, 576) if complete else (561, 557)), "edit coverage")
    return hidden


def centers(folder, hidden, *, complete=False):
    old = folder.name == "before"
    rows = read(folder, "centers")["rows"] + read(folder, "cutcenters")["rows"]
    errors = {name: [] for name in ("mesh", "normal", "projected", "direction", "frozen", "frozen_normal")}
    require(len(rows) == 216, "center coverage")
    seen = set()
    probes = {(r["group"], r["index"]): r for source in ("full", "adjfull", "cutfull")
              for r in read(folder, source)["rows"]}
    for r in rows:
        k = r["group"], r["index"]
        require("error" not in r and probes[k]["spec"] == r["spec"], k)
        if not r["fans"]:
            require(k[0] == "cutoff" or (k[0] == "more" and 78 <= k[1] <= 83), k)
            continue
        seen.add(k)
        if old:
            require(all(e["point"] == r["point"] for e in probes[k]["edits"]), k)
        else:
            spec = r["spec"]
            scale = spec["scale"]
            center = [10.3*scale-spec["gap"], 5*scale+spec["shift"]]
            direction = np.array(r["mean"][:2])-center
            unit = direction / np.linalg.norm(direction)
            require(math.dist(r["normal"], [*(-unit), 0.]) < 1e-8, k)
            require(math.dist(r["point"], [*(center+1.7*scale*unit), r["mean"][2]]) < 1e-8, k)
        require(r["fans"] == [r["node"]] and r["corners"] == 1 and r["f32" if old else "exact"] < 1e-8, k)
        require(r["degrees"][0] == r["degrees"][1], k)
        require([s["j"] for s in r["samples"]] == [0, 1], k)
        for s in r["samples"]:
            j = s["j"]
            require(abs(r["vjp"][j]-s["native"]) < 1e-7, k)
            if old:
                require(abs(r["normal_vjp"][j]) < 1e-7, k)
                require(abs(s["native"]-s["projected"]) > 1e-6 and abs(s["angular"]) > 1e-6, k)
            else:
                require(abs(s["native"]-s["projected"]) < 1e-7, k)
                require(abs(r["normal_vjp"][j]+s["angular"]) < 1e-7, k)
            ref = dict(mesh=s["native"], normal=r["normal_vjp"][j], projected=s["projected"],
                       direction=-s["angular"], frozen=s["native"], frozen_normal=r["normal_vjp"][j])
            require(len(s["edits"]) == 3, k)
            for trial in s["edits"]:
                a, b = trial["pair"]
                for name, value in ref.items():
                    if name in a and name in b:
                        fd = (b[name]-a[name])/(2*trial["step"])
                        errors[name].append(abs(fd-value))
    require(len(seen) == (190 if complete else 158) and seen == hidden, "location of wall discrepancy")
    for name, values in errors.items():
        print(name, len(values), "above 1e-6", sum(e > 1e-6 for e in values), "max", max(values))
        expected = 948 if name.startswith("frozen") else 944
        require(len(values) == (1140 if complete else expected), name)
        if old and name in ("mesh", "normal"):
            require(sum(e > 1e-6 for e in values) == 928, name)
        else:
            require(max(values) < 1e-6, name)


def posed(folder, *, complete=False):
    rows = read(folder, "posed")["rows"]
    require(len(rows) == 8, "pose coverage")
    errors = {key: [] for key in ("frozen", "fresh", "target")}
    changes = 0
    for r in rows:
        require(r["seeds"]["full_fallback_params"] == r["seeds"]["local_probe_steps"] == 0, r["spec"])
        if folder.name == "after":
            require(max(r["position"], r["normal"]) < 1e-8, r["spec"])
        require([s["param"] for s in r["checks"]] == list(range(8)), r["spec"])
        for s in r["checks"]:
            a, b = s["edits"]
            for e in (a, b):
                require(e["stable"] and e["signature"], r["spec"])
                changes += int(not e["layout"])
            for key in errors:
                def rate(name):
                    return (np.array(b[name])-a[name])/(2*s["step"])

                v, n = rate(key), rate(key+"_normal")
                w = [.23, -.57, .42]
                errors[key].append(max(math.dist(v, s["velocity"]), abs(v@w-s["reverse"]),
                                       abs(n@w-s["normal_reverse"])))
    require(changes == (0 if complete else 7), changes)
    for key, values in errors.items():
        misses = sum(q > 1e-6 for q in values)
        print(folder.name, key, "pose misses", misses, "of", len(values), "max", max(values))
        require(misses == ({"frozen": 0, "fresh": 62, "target": 48}[key]
                           if folder.name == "before" else 0), key)


def mesh_change(a, b):
    for key in ("triangles", "vertices", "closed", "disagree"):
        require(a[key] == b[key], key)
    require(slots.valid(b), b)
    delta = abs(a["signed_mm3"]/b["signed_mm3"]-1.)
    require(delta < 1e-8, delta)
    return delta


def check(root):
    controls(root)
    builds = []
    for folder in (root/"before", root/"after"):
        accepted = solids(folder, prior=False)
        status = audit(folder, accepted, prior=False)
        adjacent(folder, accepted, status)
        normals(folder, status, (("planes", 170, 680, 677), ("planar110", 96, 368, 363),
                                 ("planar111", 96, 384, 384)))
        cutoff(folder, accepted)
        replay(folder, accepted)
        misses = whole_mesh(folder, accepted)
        if not builds:
            hidden = misses
        centers(folder, hidden)
        posed(folder)
        builds.append((accepted, status))
    (a, before), (b, after) = builds
    require(before == after and Counter(after.values()) == {
        "ok": 449, "frozen": 11, "layout or geometry": 11, "velocity": 3}, "endpoint counts")
    require(a.keys() == b.keys(), "captured solids")
    deltas = []
    for key, r in a.items():
        require(dict(r, mesh=b[key]["mesh"]) == b[key], key)
        deltas.append(mesh_change(r["mesh"], b[key]["mesh"]))
    print("max relative mesh volume change", max(deltas))
    edges = [read(root/key, "edges")["rows"] for key in ("before", "after")]
    require(len(edges[0]) == 90, "near-wall controls")
    for i, (x, y) in enumerate(zip(*edges, strict=True)):
        if x != y:
            require(dict(x, mesh=y["mesh"]) == y, i)
            mesh_change(x["mesh"], y["mesh"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)

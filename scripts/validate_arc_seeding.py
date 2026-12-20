"""Collect the development edits and audit before/after line-and-arc seeding."""
import argparse
from itertools import product
import json
import math
from pathlib import Path
import tempfile

import cadquery as cq
from OCP.BRepAdaptor import BRepAdaptor_Surface
import torch

from validate_slot_incidence import check_time, motion, read, require, slots


def edits(programs=slots.cases):
    for s in programs():
        r, length = s["q"]
        for a, b in ((1., 1.), (.98, 1.), (1.02, 1.), (1., .98), (1., 1.02)):
            yield dict(shift=0.) | s, [r*a, length*b]


def inspect(path, target):
    part = cq.importers.importStep(str(path)).val()
    result = slots.describe(part, target)
    result["walls"] = []
    for face in part.Faces():
        if face.geomType() == "CYLINDER":
            surface = BRepAdaptor_Surface(face.wrapped)
            cyl = surface.Cylinder()
            result["walls"].append(dict(center=cyl.Location().Coord(), axis=cyl.Axis().Direction().Coord(),
                radius=cyl.Radius(), angle=surface.LastUParameter()-surface.FirstUParameter(),
                height=surface.LastVParameter()-surface.FirstVParameter(), area=face.Area()))
    return result


def collect(folder, programs=slots.cases):
    data = dict(**slots.header(), rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)/"edit.step"
        for i, (s, q) in enumerate(edits(programs)):
            row = dict(spec=s, q=q)
            data["rows"].append(row)
            try:
                target, _ = slots.target(s, q)
                p = slots.plan(s, pose=True)
                t = p.initial_theta(dtype=torch.float64)
                with torch.no_grad():
                    t[:2] = t.new_tensor(q)
                v, f, n, a, _, meta = p.forward_with_normals(
                    t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
                row.update(mesh=slots.measure(v.detach(), f, n.detach(), a),
                           seeds=meta.handle.analytical_seeding_stats(),
                           rates=torch.autograd.grad(slots.volume(v, f), t)[0].tolist(),
                           reference=slots.describe(slots.reference(s, q), target))
                p.export_step(t, path)
                row["direct"] = inspect(path, target)
                path.write_bytes(meta.handle.export_step_bytes())
                row["retained"] = inspect(path, target)
            except Exception as exc:
                row["error"] = repr(exc)
            print(i, row.get("rates"), row.get("error", ""), flush=True)
            (folder/"edits.json").write_text(json.dumps(data, allow_nan=False)+"\n")


def check_walls(s, q, walls):
    r, length = q
    theta = math.radians(s["angle"])
    height = 10. if s["cut"] else 12.
    count = 2 if s["split"] else 1
    require(len(walls) == 2*count, s)
    for sign in (-1, 1):
        end = (10.+s["shift"]+sign*length/2.*math.cos(theta), 7.5+sign*length/2.*math.sin(theta))
        group = [w for w in walls if math.dist(w["center"][:2], end) < 1e-7]
        require(len(group) == count and abs(sum(w["angle"] for w in group)-math.pi) < 1e-7, s)
        for w in group:
            require(abs(abs(w["axis"][2])-1.) < 1e-10 and abs(w["radius"]-r) < 1e-7
                    and abs(w["angle"]-math.pi/count) < 1e-7 and abs(w["height"]-height) < 1e-7
                    and abs(w["area"]-height*r*math.pi/count) < 1e-6, w)


def geometry(folder, programs=slots.cases):
    steps, centers, slopes, mesh, angular = [], [], [], [], []
    for i, ((s, q), row) in enumerate(zip(edits(programs), read(folder, "edits")["rows"], strict=True)):
        require(row["spec"] == s and row["q"] == q and slots.valid(row["mesh"]), i)
        target, expected = slots.target(s, q)
        ref = row["reference"]
        dx = s["shift"] * (1.-3000./target if s["cut"] else 1.)
        for key in ("reference", "direct", "retained"):
            obj = row[key]
            require(obj["valid"] and obj["solids"] == 1, (key, i))
            steps.extend((abs(obj["volume"]/target-1.), abs(obj["volume"]/ref["volume"]-1.)))
            centers.extend((math.dist(obj["centroid"], [10.+dx, 7.5, 5.]),
                            math.dist(obj["centroid"], ref["centroid"])))
            if key != "reference":
                require(obj["kinds"] == {"PLANE": 8 if s["cut"] else 4,
                                        "CYLINDER": 4 if s["split"] else 2}, i)
                check_walls(s, q, obj["walls"])
        mesh.append(abs(row["mesh"]["signed_mm3"]/target-1.))
        slopes.extend(abs(a/b-1.) for a, b in zip(row["rates"][:2], expected, strict=True))
        require(abs(row["rates"][3]) < 1e-7, i)
        if abs(row["rates"][2]) >= 1e-7:
            angular.append((i, row["rates"][2]))
    require(max(steps) < 1e-6 and max(centers) < 1e-5 and max(slopes) < .01 and max(mesh) < .01, folder)
    print(folder.name, len(mesh)*2, "STEP imports, worst volume", max(steps), "centroid", max(centers),
          "mesh", max(mesh), "slope", max(slopes), "angular failures", angular)


def pairs(folder, name, programs=slots.cases):
    pose = name == "pose"
    names = ["radius", "span"] + (["angle", "shift"] if pose else []) + ["mixed"]
    hits, changes, corners, errors = [0, 0], [0, 0], [], []
    rows = read(folder, name)["rows"]
    for i, (s, row) in enumerate(zip(programs(), rows, strict=True)):
        require(row["spec"] == (dict(shift=0.) | s if pose else s) and slots.valid(row["mesh"]), i)
        if pose:
            ends = [0., 10.] if s["cut"] else [-1., 11.]
            for corner, entry in zip(product((-1, 1), (-1, 1), ends), row["corners"], strict=True):
                require(tuple(entry["corner"]) == corner and entry["distance"] < 1e-8, i)
                corners.extend(math.dist(a, b) for a, b in zip(entry["actual"], entry["expected"], strict=True))
        for (coord, h), q in zip(product(names, (1e-5, 5e-6)), row["probes"], strict=True):
            require((coord, h) == (q["name"], q["step"]) and [e["sign"] for e in q["ends"]] == [1, -1], i)
            for e in q["ends"]:
                require(e["fresh"] and e["signature"] and e["replay"] and max(e["position"], e["normal"]) < 1e-7, i)
                changes[s["cut"]] += not e["layout"]
            stable = all(e["layout"] for e in q["ends"])
            err = max(q["errors"].values())
            errors.append(err)
            require(len(q["errors"]) == (7 if stable else 4) and q["ok"] == (stable and err < 1e-6), i)
            hits[s["cut"]] += q["ok"]
    if pose:
        require(len(corners) == 512 and max(corners) < 1e-6, name)
    else:
        require(max(errors) < 1e-6, name)
    print(folder.name, name, hits, "pairs passing, index changes", changes, "max error", max(errors),
          "junction", max(corners, default=None), "fully passing", sum(row["ok"] for row in rows))


def check(root, with_time):
    from validate_slot_incidence import geometry as original_geometry

    groups = ("local", "sweep", "near", "micro")
    for group in groups:
        old, new = [read(root/stage, group)["rows"] for stage in ("before", "after")]
        for a, b in zip(old, new, strict=True):
            require(("error" in a) == ("error" in b), a["spec"])
    for key in ("slot", "edited"):
        original_geometry(root/"before", key)
    for key in ("slot", "edited", "edits", "pose", "smotion"):
        old, new = [read(root/stage, key)["rows"] for stage in ("before", "after")]
        for i, (a, b) in enumerate(zip(old, new, strict=True)):
            field = "seeds" if "seeds" in a else "seeding"
            sa, sb = a.pop(field), b.pop(field)
            require(sa["local_probe_steps"] == 2 and not sa["full_fallback_params"], (key, i))
            require(sb == dict(sa, local_probe_steps=0, analytical_steps=sa["analytical_steps"]+2), (key, i))
            # OCCT independently rebuilds the reference. Check its metrics
            # separately, allowing for floating-point integration order.
            if key == "edits":
                a.pop("reference")
                b.pop("reference")
            a.pop("ok", None)
            b.pop("ok", None)
            require(a == b, (key, i))
    for stage in ("before", "after"):
        folder = root/stage
        geometry(folder)
        for key in ("smotion", "pose"):
            pairs(folder, key)
        for group in groups:
            require(motion(folder, group) == (0, 4 if group == "micro" else 0), group)
        if with_time:
            check_time(folder)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--collect", action="store_true")
    parser.add_argument("--skip-time", action="store_true")
    args = parser.parse_args()
    if args.collect:
        collect(args.folder)
    else:
        check(args.folder, not args.skip_time)

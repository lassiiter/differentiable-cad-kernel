"""Tangent circular rounds on single edges and parallel sets of a rigid box."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

import cadquery as cq
import numpy as np

import solidgrad as dc
import solidgrad._solidgrad
from probe_chamfer_limits import cases
from probe_selective_fillets import selection
from validate_all_chamfers import cost
from validate_bore_arrays import motion, RESOLUTIONS
from validate_box_fillets import mesh
from validate_selective_chamfers import compare, fixtures, matrix, midpoint, predicted, SIDES

SEED = 731965


def inputs(mode, reserved):
    if mode == "limits" and not reserved:
        for i, c in enumerate(cases()):
            yield dict(id=i, x=[12., 10., 8., c["size_mm"], 0., 0., 0., 0., 0.],
                       query=c["query"], reason=c["reason"])
        return
    for i, case in enumerate(fixtures(reserved, SEED)):
        x, axis, side = case["x"], case["axis"], case["side"]
        k = 4 if side is None else 1
        if mode == "cost" and (x[3] != 1.25 or side not in (None, [0, 0])):
            continue
        R = matrix(x)
        query = (dict(direction=R[:, axis].tolist()) if side is None else
                 dict(near=(R @ midpoint(x[:3], axis, side)+x[6:]).tolist()))
        r = dict(id=i, **case, query=query, count=k)
        if mode == "limits":
            width = min(x[j] for j in range(3) if j != axis)
            for shift, reason in ((0., "collapse"), (.001, "overcut")):
                y = x.copy()
                y[3] = width/(2 if k == 4 else 1)+shift
                yield dict(r, x=y, reason=reason)
        elif mode == "motion":
            for n in RESOLUTIONS:
                yield dict(r, segments=n)
        else:
            yield r


def target(x, axis, side):
    # The endpoints match a straight bevel with the same setback.
    q = predicted(x, axis, side)
    w = np.array(x[:3])
    a = 1-np.pi/4
    r = x[3]
    volume = np.prod(w)
    first = volume*w/2
    grad = np.zeros(9)
    grad[:3] = volume/w
    centers = []
    ij = [j for j in range(3) if j != axis]
    R = matrix(x)
    for pair in SIDES if side is None else [side]:
        point = midpoint(w, axis, pair)
        inward = np.zeros(3)
        inward[ij] = 1-2*np.array(pair)
        removed = a*w[axis]*r*r
        volume -= removed
        first -= removed*(point+inward*r*(5/6-np.pi/4)/a)
        grad[axis] -= a*r*r
        grad[3] -= 2*a*w[axis]*r
        for end in (0., w[axis]):
            point[axis] = end
            centers.append((R @ (point+inward*r)+x[6:]).tolist())
    q.update(mm3=float(volume), gradient=grad.tolist(), center_mm=(R @ (first/volume)+x[6:]).tolist(),
             centers=centers, direction=R[:, axis].tolist(), radius=r)
    return q


def reference(x, axis, side):
    work = cq.Workplane("XY").box(*x[:3], centered=(False, False, False))
    selector = ("|"+"XYZ"[axis] if side is None else
                cq.selectors.NearestToPointSelector(tuple(midpoint(x[:3], axis, side))))
    edges = work.edges(selector)
    if edges.size() != (4 if side is None else 1):
        raise ValueError("ambiguous reference selection")
    part = edges.fillet(x[3]).val()
    return part.rotate((0, 0, 0), (1, 0, 0), x[4]).rotate((0, 0, 0), (0, 0, 1), x[5]).translate(tuple(x[6:]))


def geometry(part, expected, k):
    q = compare(part, expected)
    faces = part.Faces()
    edges = part.Edges()
    q["surfaces"] = dict(Counter(f.geomType() for f in faces))
    q["curves"] = dict(Counter(e.geomType() for e in edges))
    q["ok"] = False
    if q["curves"] != {"CIRCLE": 2*k, "LINE": 12+k} or q["surfaces"] != {"CYLINDER": k, "PLANE": 6}:
        return q
    arcs = [e for e in edges if e.geomType() == "CIRCLE"]
    r = expected["radius"]
    centers = np.array([e.arcCenter().toTuple() for e in arcs])
    D = np.linalg.norm(centers[:, None, :]-np.array(expected["centers"])[None, :, :], axis=2)
    q["arc_center_mm"] = float(max(D.min(0).max(), D.min(1).max()))
    q["arc_length_mm"] = max(abs(e.Length()-r*np.pi/2) for e in arcs)
    q["radius_mm"] = max(abs(e.radius()-r) for e in arcs)
    axes, normals = [], []
    for face in faces:
        if face.geomType() != "CYLINDER":
            continue
        cyl = face._geomAdaptor().Cylinder()
        axis = np.array(cyl.Axis().Direction().Coord())
        axes.append(float(np.linalg.norm(np.cross(axis, expected["direction"]))))
        q["radius_mm"] = max(q["radius_mm"], abs(cyl.Radius()-r))
        for edge in face.Edges():
            if edge.geomType() != "LINE":
                continue
            wall, = [f for f in faces if f.geomType() == "PLANE" and any(e.isSame(edge) for e in f.Edges())]
            normals.append((wall.normalAt()-face.normalAt(edge.Center())).Length)
    q["axis"] = max(axes)
    q["tangencies"] = len(normals)
    q["normal"] = max(normals)
    q["ok"] = bool(q["valid"] and q["vertices"] == 8+2*k and q["tangencies"] == 2*k
                   and q["volume_rel"] < 1e-8 and max(q[key] for key in
                   ("vertex_mm", "center_mm", "arc_center_mm", "arc_length_mm", "radius_mm", "normal", "axis")) < 1e-6)
    return q


def evaluate(r, mode, path):
    p = selection(r)
    x = r["x"]
    if mode == "limits":
        for name, call in (("capture", lambda: p.capture(x)), ("step", lambda: p.export_step(x, path))):
            try:
                call()
                r[name] = dict(accepted=True)
            except dc.CadBuildError as exc:
                r[name] = dict(accepted=False, reason=str(exc)[:360])
        return not (r["capture"]["accepted"] or r["step"]["accepted"])
    if mode == "motion":
        return motion(r, p, r["segments"], indices=range(9), check_rounding=True)
    if mode == "cost":
        h = p.capture(x, circle_segments=48)
        r["topology"] = h.signature.as_tuple()[:4]
        r["samples"] = len(h.vertices_f64_bytes())//24
        return cost(r, p)
    ok = True
    for label, shift in (("nominal", 0.), ("edited", -.01)):
        y = x.copy()
        y[3] += shift
        args = y, r["axis"], r["side"]
        q = r[label] = dict(expected=target(*args))
        for key, fn in (("occt", lambda: reference(*args)),
                        ("dcad", lambda: cq.importers.importStep(str(p.export_step(y, path))).val())):
            try:
                q[key] = geometry(fn(), q["expected"], r["count"])
                if key == "dcad":
                    q[key]["bytes"] = path.stat().st_size
            except Exception as exc:
                q[key] = dict(ok=False, error=repr(exc)[:480])
            ok = ok and q[key]["ok"]
    for n in RESOLUTIONS:
        try:
            r[str(n)] = mesh(p, r["nominal"]["expected"], n)
        except Exception as exc:
            r[str(n)] = dict(ok=False, error=repr(exc)[:480])
        ok = ok and r[str(n)]["ok"]
    return ok


def run(args):
    meta = dict(mode=args.mode, seed=SEED if args.reserved else None, cadquery=cq.__version__,
                revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest())
    rows = []
    if args.output.exists():
        prev = json.loads(args.output.read_bytes())
        rows = prev.pop("rows")
        if prev != meta:
            raise ValueError("changed build or settings")
    with tempfile.TemporaryDirectory() as folder:
        for i, r in enumerate(inputs(args.mode, args.reserved)):
            if i < len(rows):
                if any(rows[i][k] != v for k, v in r.items()):
                    raise ValueError("changed inputs")
                continue
            try:
                r["ok"] = evaluate(r, args.mode, Path(folder)/f"{i}.step")
            except Exception as exc:
                r.update(ok=False, error=repr(exc)[:480])
            rows.append(r)
            path = args.output.with_suffix(".tmp")
            path.write_text(json.dumps(dict(**meta, rows=rows), allow_nan=False, separators=(",", ":"))+"\n")
            path.replace(args.output)
            print(i, r["ok"], r.get("error", ""), flush=True)
    return rows and all(r["ok"] for r in rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--mode", choices=("static", "motion", "limits", "cost"), default="static")
    parser.add_argument("--reserved", action="store_true")
    args = parser.parse_args()
    if args.mode == "cost" and args.reserved:
        parser.error("cost is measured on the six development controls")
    raise SystemExit(0 if run(args) else 1)

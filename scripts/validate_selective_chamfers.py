"""Box chamfer plane, incidence, STEP and native differentiation protocol."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import random
import subprocess
import tempfile

import cadquery as cq
import numpy as np
import torch

import solidgrad as dc
import solidgrad._solidgrad
from validate_bore_arrays import analytical, motion, RESOLUTIONS
from validate_opening_replay import measure, valid

SEED = 593821
SIDES = list(itertools.product((0, 1), repeat=2))


def fixtures(reserved=False, seed=SEED):
    rng = random.Random(seed)
    for rep, axis, side in itertools.product(range(2 if reserved else 1), range(3), [*SIDES, None]):
        for d in ((None,) if reserved else (.25, 1.25, 3.9)):
            x = [12., 10., 8., d, 0., 0., 0., 0., 0.]
            if reserved:
                x[:3] = [rng.uniform(6., 20.) for _ in range(3)]
                x[3] = rng.uniform(.05, .4)*min(x[j] for j in range(3) if j != axis)
                x[4:6] = [rng.uniform(-45., 45.) for _ in range(2)]
                x[6:] = [rng.uniform(-10., 10.) for _ in range(3)]
            yield dict(rep=rep, axis=axis, side=list(side) if side is not None else None, x=x)


def matrix(x):
    a, b = np.deg2rad(x[4:6])
    c, s = np.cos(a), np.sin(a)
    p, q = np.cos(b), np.sin(b)
    return np.array([[p, -q, 0.], [q, p, 0.], [0., 0., 1.]]) @ np.array(
        [[1., 0., 0.], [0., c, -s], [0., s, c]])


def midpoint(size, axis, side):
    point = np.array(size)/2
    ij = [k for k in range(3) if k != axis]
    point[ij] = np.array(size)[ij]*side
    return point


def model(row):
    x, axis, side = row["x"], row["axis"], row["side"]
    m = dc.Model()
    t = [m.param(f"x{i}", v) for i, v in enumerate(x)]
    part = m.cube(*t[:3]).rotate(t[4], 0., 0.).rotate(0., 0., t[5]).translate(*t[6:])
    R = matrix(x)
    if side is None:
        query = dict(direction=R[:, axis].tolist())
    else:
        query = dict(near=(R @ midpoint(x[:3], axis, side)+x[6:]).tolist())
    return m.compile(part.chamfer_edges(t[3], **query))


def predicted(x, axis, side):
    size = np.array(x[:3])
    length, d = x[axis], x[3]
    ij = [k for k in range(3) if k != axis]
    volume = size.prod()
    first = volume*size/2
    gradient = np.zeros(len(x))
    gradient[:3] = volume/size
    points = []
    count = 0
    for pair in SIDES:
        edge = midpoint(size, axis, pair)
        signed = 1.-2.*np.array(pair)
        cut = side is None or tuple(side) == pair
        if cut:
            count += 1
            delta = length*d*d/2
            center = edge.copy()
            center[ij] += signed*d/3
            first -= delta*center
            volume -= delta
            gradient[axis] -= d*d/2
            gradient[3] -= length*d
        for end in (0., length):
            edge[axis] = end
            if cut:
                for k, sign in zip(ij, signed):
                    points.append(edge + sign*d*np.eye(3)[k])
            else:
                points.append(edge.copy())
    R = matrix(x)
    return dict(mm3=volume, center_mm=(R @ (first/volume)+x[6:]).tolist(),
                vertices_mm=(np.array(points) @ R.T + x[6:]).tolist(), faces=6+count,
                gradient=gradient.tolist())


def reference(x, axis, side):
    q = cq.Workplane("XY").box(*x[:3], centered=(False, False, False))
    selector = ("|"+"XYZ"[axis] if side is None else
                cq.selectors.NearestToPointSelector(tuple(midpoint(x[:3], axis, side))))
    edges = q.edges(selector)
    if edges.size() != (4 if side is None else 1):
        raise ValueError("wrong reference edge selection")
    solid = edges.chamfer(x[3]).val()
    return (solid.rotate((0, 0, 0), (1, 0, 0), x[4]).rotate((0, 0, 0), (0, 0, 1), x[5])
            .translate(tuple(x[6:])))


def compare(solid, expected):
    points = np.array([v.Center().toTuple() for v in solid.Vertices()])
    target = np.array(expected["vertices_mm"])
    distances = np.linalg.norm(points[:, None, :]-target[None, :, :], axis=2)
    faces = solid.Faces()
    edges = solid.Edges()
    q = dict(valid=solid.isValid() and len(solid.Solids()) == 1, faces=len(faces), edges=len(edges),
             vertices=len(points), planar=all(f.geomType() == "PLANE" for f in faces),
             straight=all(e.geomType() == "LINE" for e in edges),
             volume_rel=abs(solid.Volume(1e-9)/expected["mm3"]-1),
             center_mm=float(np.linalg.norm(np.array(solid.Center().toTuple())-expected["center_mm"])),
             vertex_mm=float(max(distances.min(0).max(), distances.min(1).max())))
    q["ok"] = (q["valid"] and q["planar"] and q["straight"] and q["faces"] == expected["faces"]
               and q["vertices"] == len(target) and q["edges"] == len(target)+len(faces)-2
               and q["vertex_mm"] < 1e-6 and q["volume_rel"] < 1e-8 and q["center_mm"] < 1e-6)
    return q


def static(p, expected, n):
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, normals, attrs, _, meta = p.forward_with_normals(
        t, circle_segments=n, retain_handle=True, mesh_dtype=t.dtype)
    q = dict(mesh=measure(v.detach(), f, normals.detach(), attrs),
             rounded=measure(v.detach().float().double(), f, normals.detach(), attrs),
             seeding=meta.handle.analytical_seeding_stats())
    a, b, c = v[f.long()].unbind(1)
    volume = (a*torch.cross(b, c, dim=1)).sum()/6
    grad, = torch.autograd.grad(volume, t)
    target = np.array(expected["gradient"])
    q.update(gradient=grad.tolist(), volume_rel=abs(volume.item()/expected["mm3"]-1),
             scaled=(np.abs(grad.numpy()-target)/np.maximum(1., np.abs(target))).tolist())
    q["ok"] = (valid(q["mesh"]) and valid(q["rounded"]) and analytical(q["seeding"])
               and q["volume_rel"] < 1e-8 and max(q["scaled"]) < 1e-6)
    return q


def evaluate(row, mode, path):
    x, axis, side = row["x"], row["axis"], row["side"]
    p = model(row)
    if mode == "motion":
        return motion(row, p, row["segments"], indices=range(len(x)), check_rounding=True)
    for label, shift in (("nominal", 0.), ("edited", -.01)):
        y = x.copy()
        y[3] += shift
        expected = predicted(y, axis, side)
        q = row[label] = dict(expected=expected, occt=compare(reference(y, axis, side), expected))
        if mode != "reference":
            try:
                step = p.export_step(y, path)
                q["dcad"] = compare(cq.importers.importStep(str(step)).val(), expected)
                q["dcad"]["bytes"] = step.stat().st_size
            except Exception as exc:
                q["dcad"] = dict(ok=False, error=repr(exc)[:500])
    checks = [row[k]["occt"]["ok"] for k in ("nominal", "edited")]
    if mode == "reference":
        return all(checks)
    checks.extend(row[k]["dcad"]["ok"] for k in ("nominal", "edited"))
    for n in RESOLUTIONS:
        try:
            row[str(n)] = static(p, row["nominal"]["expected"], n)
        except Exception as exc:
            row[str(n)] = dict(ok=False, error=repr(exc)[:500])
        checks.append(row[str(n)]["ok"])
    return all(checks)


def run(args):
    meta = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), mode=args.mode,
                seed=SEED if args.reserved else None, shard=args.shard, cadquery=cq.__version__)
    rows = []
    if args.output.exists():
        saved = json.loads(args.output.read_bytes())
        rows = saved.pop("rows")
        if saved != meta:
            raise ValueError("header changed")
    with tempfile.TemporaryDirectory() as tmp:
        i = 0
        for j, case in enumerate(fixtures(args.reserved)):
            if j % args.shard[1] != args.shard[0]:
                continue
            for n in (RESOLUTIONS if args.mode == "motion" else (None,)):
                r = dict(id=j, segments=n, **case)
                i += 1
                if len(rows) >= i:
                    if any(rows[i-1][key] != value for key, value in r.items()):
                        raise ValueError("case changed")
                    continue
                try:
                    r["ok"] = evaluate(r, args.mode, Path(tmp)/f"{j}.step")
                except Exception as exc:
                    r.update(ok=False, error=repr(exc)[:480])
                rows.append(r)
                temp = args.output.with_suffix(".tmp")
                temp.write_text(json.dumps(dict(**meta, rows=rows), indent=2, allow_nan=False)+"\n")
                temp.replace(args.output)
                print(j, n, r["ok"], r.get("error", ""), flush=True)
    return rows and all(r["ok"] for r in rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--mode", choices=("static", "reference", "motion"), default="static")
    parser.add_argument("--reserved", action="store_true")
    parser.add_argument("--shard", type=int, nargs=2, default=[0, 1])
    args = parser.parse_args()
    if not 0 <= args.shard[0] < args.shard[1]:
        parser.error("use zero-based index and total shard count")
    raise SystemExit(0 if run(args) else 1)

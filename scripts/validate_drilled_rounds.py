"""Check a through-bore bounded by two planar faces of rounded stock."""

import argparse
from collections import Counter
import hashlib
import itertools
import json
from pathlib import Path
import random
import subprocess
import tempfile

import cadquery as cq
import numpy as np

import solidgrad._solidgrad
from probe_drilled_motion import part
from validate_all_chamfers import cost
from validate_bore_arrays import motion, RESOLUTIONS
from validate_box_fillets import expected, mesh
from validate_selective_chamfers import matrix
from validate_selective_fillets import target

SEED = 814327
SCOPES = ("one", "vertical", "all")


def inputs(mode, reserved):
    draw = random.Random(SEED).uniform
    for i, (rep, scope) in enumerate(itertools.product(range(10 if reserved else 6), SCOPES)):
        if reserved:
            size = [draw(9, 20) for _ in range(3)]
            r = draw(.03, .2)*min(size)
            hole = [draw(.05, .15)*min(size[:2]), *(draw(.45, .55)*a for a in size[:2])]
            angles = [draw(-50, 50) for _ in range(2)]
            shift = [draw(-10, 10) for _ in range(3)]
        else:
            size, hole = [12., 10., 8.], [1.5, 6.2, 5.]
            r = (.25, 1.25, 2.5)[rep % 3]
            angles = [23., -31.] if rep >= 3 else [0., 0.]
            shift = [2., -7., 4.] if rep >= 3 else [0., 0., 0.]
        for n in (RESOLUTIONS if mode == "motion" else [None]):
            yield dict(id=i, scope=scope, x=[*size, r, *hole, *angles], shift=shift, segments=n)


DOUBLE_SEED = 372911


def double_inputs(mode, reserved):
    draw = random.Random(DOUBLE_SEED).uniform
    for i, (rep, scope) in enumerate(itertools.product(range(10 if reserved else 12), SCOPES)):
        if reserved:
            size = [draw(10, 20) for _ in range(3)]
            r = draw(.04, .18)*min(size)
            holes = [[draw(.04, .09)*min(size[:2]), draw(lo, hi)*size[0], draw(.38, .62)*size[1]]
                     for lo, hi in ((.30, .36), (.64, .70))]
            angles = [draw(-50, 50) for _ in range(2)]
            shift = [draw(-10, 10) for _ in range(3)]
        else:
            size = [12., 10., 8.]
            holes = [[1., 4., 5.], [1., 8., 5.] if rep < 6 else [.8, 7.75, 5.5]]
            r = (.25, 1.25, 2.5)[rep % 3]
            angles = [23., -31.] if rep % 6 >= 3 else [0., 0.]
            shift = [2., -7., 4.] if rep % 6 >= 3 else [0., 0., 0.]
        for n in (RESOLUTIONS if mode == "motion" else [None]):
            yield dict(id=i, scope=scope, x=[*size, r, *holes[0], *angles, *holes[1]], shift=shift, segments=n)


def reference(scope, x, shift):
    if len(x) == 12:
        q = reference(scope, x[:9], shift)
        z, b, u, v = x[2], *x[9:]
        cut = np.pi*b*b*z
        start = matrix([*x[:4], *x[7:9]]) @ [u, v, 0.] + shift
        axis = np.array(q["axis"])
        first = np.array(q["center_mm"])*q["mm3"]-cut*(start+axis*z/2)
        q["mm3"] -= cut
        q["center_mm"] = (first/q["mm3"]).tolist()
        q["rims"].extend([start.tolist(), (start+axis*z).tolist()])
        q["gradient"][2] -= np.pi*b*b
        q["gradient"].extend([-2*np.pi*b*z, 0., 0.])
        return q
    w = [*x[:4], *x[7:], *shift]
    stock = expected(w) if scope == "all" else target(w, 2, [0, 0] if scope == "one" else None)
    z, b, u, v = x[2], *x[4:7]
    cut = np.pi*b*b*z
    vol = stock["mm3"]-cut
    R = matrix(w)
    axis = R[:, 2]
    start = R @ [u, v, 0.] + shift
    center = (np.array(stock["center_mm"])*stock["mm3"]-cut*(start+axis*z/2))/vol
    grad = stock["gradient"][:4]+[-2*np.pi*b*z, 0., 0., 0., 0.]
    grad[2] -= np.pi*b*b
    return dict(mm3=vol, gradient=grad, center_mm=center.tolist(), axis=axis.tolist(),
                rims=[start.tolist(), (start+axis*z).tolist()], vertices=stock["vertices_mm"])


def occt(scope, x, shift):
    box = cq.Workplane("XY").box(*x[:3], centered=(False, False, False))
    if scope == "plain":
        stock = box.val()
    else:
        selector = dict(one=cq.selectors.NearestToPointSelector((0., 0., x[2]/2)), vertical="|Z", all=None)[scope]
        stock = box.edges(selector).fillet(x[3]).val()
    tool = cq.Solid.makeCylinder(x[4], x[2]+2, (x[5], x[6], -1.))
    solid = stock.cut(tool)
    if len(x) == 12:
        solid = solid.cut(cq.Solid.makeCylinder(x[9], x[2]+2, (x[10], x[11], -1.)))
    return solid.rotate((0, 0, 0), (1, 0, 0), x[7]).rotate((0, 0, 0), (0, 0, 1), x[8]).translate(tuple(shift))


def compare(s, scope, ref, x, shift):
    k = dict(plain=0, one=1, vertical=4, all=12)[scope]
    radii = [x[4]] if len(x) == 9 else [x[4], x[9]]
    holes = len(radii)
    faces, edges = s.Faces(), s.Edges()
    surfaces = Counter(f.geomType() for f in faces)
    curves = Counter(e.geomType() for e in edges)
    q = dict(valid=s.isValid() and len(s.Solids()) == 1, surfaces=dict(surfaces), curves=dict(curves),
             volume_rel=abs(s.Volume(1e-9)/ref["mm3"]-1),
             center_mm=float(np.linalg.norm(np.array(s.Center().toTuple())-ref["center_mm"])), ok=False)
    if (surfaces != Counter(PLANE=6, CYLINDER=k+holes, SPHERE=8 if k == 12 else 0)
            or curves != Counter(CIRCLE=2*k+2*holes, LINE=12+k+holes)):
        return q
    points = np.array([v.Center().toTuple() for v in s.Vertices()])
    vertices = np.array(ref["vertices"])
    distances = np.linalg.norm(points[:, None, :]-vertices[None, :, :], axis=2)
    q["vertex_mm"] = float(distances.min(0).max())
    # The two bore seam vertices may differ in azimuth between kernels.
    seam = points[distances.min(1) > 1e-6]
    if len(seam) != 2*holes:
        return q
    local = (points-shift) @ matrix([*x[:4], *x[7:9]])
    q["bounds_mm"] = float(max(abs(local.min(0)).max(), abs(local.max(0)-x[:3]).max()))
    circles = [e for e in edges if e.geomType() == "CIRCLE"]
    rims = [e for e in circles if e.IsClosed()]
    if len(rims) != 2*holes:
        return q
    centers = np.array([e.arcCenter().toTuple() for e in rims])
    q["rim_mm"] = float(np.linalg.norm(centers[:, None, :]-ref["rims"], axis=2).min(0).max())
    def rim_radius(edge):
        # Identify a bore geometrically, independently of face or loop order.
        i = np.linalg.norm(np.array(edge.arcCenter().toTuple())-ref["rims"], axis=1).argmin()
        return radii[i//2]

    q["arc_mm"] = max(abs(e.Length()-(2*np.pi*rim_radius(e) if e.IsClosed() else np.pi*x[3]/2))
                      for e in circles)
    radius, normals, axes = [], [], []
    R = matrix([*x[:4], *x[7:9]])
    for f in faces:
        if f.geomType() == "SPHERE":
            radius.append(abs(f._geomAdaptor().Sphere().Radius()-x[3]))
        if f.geomType() != "CYLINDER":
            continue
        cyl = f._geomAdaptor().Cylinder()
        axis = np.array(cyl.Axis().Direction().Coord())
        bore = any(e.IsClosed() for e in f.Edges())
        wanted = rim_radius(next(e for e in f.Edges() if e.IsClosed())) if bore else x[3]
        radius.append(abs(cyl.Radius()-wanted))
        axes.append(float(min(np.linalg.norm(np.cross(axis, d)) for d in (R.T if k == 12 and not bore else [ref["axis"]]))))
        if bore:
            continue
        for e in f.Edges():
            if e.geomType() == "LINE" or k == 12:
                other, = [g for g in faces if not g.isSame(f) and any(a.isSame(e) for a in g.Edges())]
                p = e.positionAt(.5)
                normals.append((other.normalAt(p)-f.normalAt(p)).Length)
    q.update(radius_mm=max(radius), axis=max(axes), normal=max(normals, default=0.), contacts=len(normals))
    q["ok"] = bool(q["valid"] and q["volume_rel"] < 1e-8 and q["contacts"] == (4 if k == 12 else 2)*k
                   and max(q[t] for t in ("center_mm", "vertex_mm", "bounds_mm", "rim_mm", "arc_mm",
                                          "radius_mm", "axis", "normal")) < 1e-6)
    return q


def evaluate(row, mode, path):
    scope, x, shift = row["scope"], row["x"], row["shift"]
    if len(x) == 12:
        from probe_double_drilled_rounds import part as double_part
        p = double_part(scope, x, shift)
    else:
        p = part(scope, x, shift)
    if mode == "cost":
        return cost(row, p, details=True)
    if mode == "motion":
        return motion(row, p, row["segments"], indices=range(len(x)), check_rounding=True)
    ok = True
    for key, edit in (("nominal", 0.), ("edited", .01)):
        y = x.copy()
        y[9 if len(x) == 12 else 4] += edit
        ref = reference(scope, y, shift)
        q = row[key] = dict(expected=ref)
        for name, fn in (("occt", lambda: occt(scope, y, shift)),
                         ("dcad", lambda: cq.importers.importStep(str(p.export_step(y, path))).val())):
            try:
                q[name] = compare(fn(), scope, ref, y, shift)
            except Exception as exc:
                q[name] = dict(ok=False, error=repr(exc)[:480])
            ok = ok and q[name]["ok"]
    for n in RESOLUTIONS:
        try:
            row[str(n)] = mesh(p, row["nominal"]["expected"], n)
        except Exception as exc:
            row[str(n)] = dict(ok=False, error=repr(exc)[:480])
        ok = ok and row[str(n)]["ok"]
    return ok


def run(args):
    cases, seed = (double_inputs, DOUBLE_SEED) if args.double else (inputs, SEED)
    meta = dict(mode=args.mode, seed=seed if args.reserved else None, cadquery=cq.__version__,
                revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest())
    rows = []
    if args.output.exists():
        prev = json.loads(args.output.read_bytes())
        rows = prev.pop("rows")
        if prev != meta:
            raise ValueError("changed build or settings")
    with tempfile.TemporaryDirectory() as folder:
        for i, r in enumerate(cases(args.mode, args.reserved)):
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
    parser.add_argument("--mode", choices=("static", "motion", "cost"), default="static")
    parser.add_argument("--double", action="store_true")
    parser.add_argument("--reserved", action="store_true")
    args = parser.parse_args()
    if args.mode == "cost" and args.reserved:
        parser.error("cost is measured only on development controls")
    raise SystemExit(0 if run(args) else 1)

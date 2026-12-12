"""Independent OCCT surface evaluation and moving-solid reference."""
import hashlib
import json
import math
from pathlib import Path
import platform
import re

import OCP
import cadquery as cq
import numpy as np
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.Geom import Geom_BSplineSurface
from OCP.TColgp import TColgp_Array2OfPnt
from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal
from OCP.gp import gp_Pnt, gp_Vec

from fixture_summary import text

ROOT = Path("target/occt_inner/patch127")
OUT = Path("docs/results/occt_inner/fixtures/patch127.json")


def array(kind, values):
    out = kind(1, len(values))
    for i, x in enumerate(values, 1):
        out.SetValue(i, x)
    return out


def surface(points, u, v, du, dv):
    poles = TColgp_Array2OfPnt(1, len(points), 1, len(points[0]))
    for i, row in enumerate(points, 1):
        for j, p in enumerate(row, 1):
            poles.SetValue(i, j, gp_Pnt(*p))
    def knots(t):
        return array(TColStd_Array1OfReal, t)
    def mult(t, degree):
        return array(TColStd_Array1OfInteger, [degree+1] + [1]*(len(t)-2) + [degree+1])
    return Geom_BSplineSurface(poles, knots(u), knots(v), mult(u, du), mult(v, dv), du, dv)


def patch(spline, t):
    def point(i, j):
        return (2*i+.2*j+.04*j*j*t+.035*i*t*t,
                1.7*j-.1*i-.12*i*t+.015*j*j*t*t,
                .3*i*j+.15*i*i-.4*j*j+(.13*i*j+.23)*t+(-.1*j+.05*i)*t*t)
    if spline:
        return surface([[point(i, j) for j in range(4)] for i in range(6)],
                       [-2., -.6, 1.2, 3.], [.25, 1.25, 2.75], 3, 2)
    return surface([[point(i, j) for j in range(2)] for i in range(2)],
                   [0., 1.], [0., 1.], 1, 1)


def parse(line):
    return {k: json.loads(v) for k, v in re.findall(r"(\w+)=(\[[^\]]+\]|[^\s]+)", line)}


def projected(row):
    spline, uv, h = row["spline"], row["uv"], row["step"]
    s = patch(spline, 0.)
    p, du, dv = gp_Pnt(), gp_Vec(), gp_Vec()
    s.D1(*uv, p, du, dv)
    normal = np.array(du.Crossed(dv).Normalized().Coord())
    def pos(t):
        width = np.array([5., 2.5]) if spline else np.ones(2)
        q = uv + width*np.array([.18*t+.07*t*t, -.23*t+.06*t*t])
        return np.array(patch(spline, t).Value(*q).Coord())
    a, b, c = map(pos, [-h, 0., h])
    first = (c-a)/(2*h)
    second = ((c-b)+(a-b))/h**2
    errors = [np.linalg.norm(b-row["xyz"]), np.linalg.norm(normal-row["gradient"]),
              np.linalg.norm(first-row["velocity"]), abs(second@normal-row["rhs"]),
              np.linalg.norm(second-row["solved"])]
    return dict(native=row, samples=np.stack([a,b,c]).tolist(), normal=normal.tolist(),
                first=first.tolist(), second=second.tolist(), errors=errors,
                ok=bool(np.all(np.array(errors) < [1e-10, 1e-10, 1e-6, 1e-6, 1e-6])))


def solid(name, t, lifts=None):
    h = 8+.8*t-.15*t*t
    if name == "twist":
        phi = math.degrees(.25+.33*t-.13*t*t)
        return (cq.Workplane("XY").rect(12, 10).workplane(offset=h)
                .transformed(rotate=(0, 0, phi)).rect(8, 6).loft(ruled=True).val())
    if lifts is None:
        lifts = [3.2+.7*t+.2*t*t, 2.1-.4*t+.3*t*t]
    base = cq.Solid.makeBox(12, 10, h)
    def point(i, j):
        z = [0, *lifts, 0][j] if i in (1, 2) else 0
        return (4*i, 10*j/3, h+z)
    top = surface([[point(i, j) for j in range(4)] for i in range(4)],
                  [0., 1.], [0., 1.], 3, 3)
    face = cq.Face(BRepBuilderAPI_MakeFace(top, 1.e-8).Face())
    return cq.Solid.makeSolid(cq.Shell.makeShell([f for f in base.Faces()
                                               if f.Center().z < h-.01] + [face]))


def volume(name):
    if name == "dome":
        return 120*np.array([8+5.3/8, .8+.3/8, -.3+1./8])
    c, s = math.cos(.25), math.sin(.25)
    area = 56+152*c/6
    da = -152*s*.33/6
    dda = 152*(s*.26-c*.33**2)/6
    return np.array([8*area, .8*area+8*da, -.3*area+1.6*da+8*dda])


def distances(a, b):
    target, = b.Shells()
    pts = [v.Center() for v in a.Vertices()]
    pts.extend(e.positionAt(t) for e in a.Edges() for t in [.15, .5, .85])
    for face in a.Faces():
        if face.geomType() == "BSPLINE":
            pts.extend(face.positionAt(u, v) for u in [.1, .35, .65, .9] for v in [.2, .5, .8])
    return [target.distance(cq.Vertex.makeVertex(*p.toTuple())) for p in pts]


def compare(name, log):
    ref = solid(name, 0.)
    step = ROOT/(name+".step")
    body = cq.importers.importStep(str(step)).val()
    for s in (ref, body):
        assert s.isValid() and len(s.Solids()) == len(s.Shells()) == 1
    exact = volume(name)
    boundary = [distances(a,b) for a,b in ((ref,body),(body,ref))]
    cuts = [ref.cut(body).Volume(), body.cut(ref).Volume()]
    err = [abs(body.Volume()/exact[0]-1), abs(body.Area()/ref.Area()-1)]
    probes = []
    for h in [.01, .005]:
        samples = [solid(name, k*h) for k in [-2,-1,0,1,2]]
        assert all(s.isValid() and len(s.Solids()) == 1 for s in samples)
        a,b,c,d,e = [s.Volume() for s in samples]
        fd = np.array([c,(a-8*b+8*d-e)/(12*h),(-a+16*b-30*c+16*d-e)/(12*h*h)])
        probes.append(dict(h=h, values=[a,b,c,d,e], fd=fd.tolist(),
                           relative=abs(fd/exact-1).tolist()))
    meshes = [parse(line.split("solid="+name)[1]) for line in log.splitlines() if "solid="+name in line]
    for mesh in meshes:
        mesh["relative"] = abs(mesh["volume"]/exact-1).tolist()
        mesh["fresh"] = [parse(line.split("fresh="+name)[1]) for line in log.splitlines()
                         if f"fresh={name} n={mesh['n']} " in line]
    return dict(name=name, reference=[ref.Volume(),ref.Area()], step=[body.Volume(),body.Area()],
                step_sha256=hashlib.sha256(step.read_bytes()).hexdigest(),
                valid=body.isValid(), solids=len(body.Solids()), shells=len(body.Shells()),
                faces=[f.geomType() for f in body.Faces()], step_error=err, boundary=boundary,
                cuts=cuts, analytic=exact.tolist(), probes=probes, meshes=meshes)


if __name__ == "__main__":
    rows = [projected(parse("spline="+line.split("spline=")[1]))
            for line in text("patch_after127.log").splitlines() if "spline=" in line]
    assert len(rows) == 16 and all(row["ok"] for row in rows)
    print("projection",np.max([row["errors"] for row in rows], axis=0))
    log = text("psolidfix127.log")
    solids = [compare(name, log) for name in ["dome", "twist"]]
    for q in solids:
        assert max(q["step_error"]) < 1e-8
        assert max(map(max, q["boundary"])) < 1e-6 and max(map(abs, q["cuts"])) < 1e-6
        assert len(q["probes"]) == 2 and max(max(p["relative"]) for p in q["probes"]) < 1e-8
        assert [m["n"] for m in q["meshes"]] == [16, 32, 64, 128]
        assert max(q["meshes"][-1]["relative"]) < 1e-4
        for m in q["meshes"]:
            assert m["bad"] == 0 and abs(m["volume"][1]-m["reverse"]) < 1e-8
            assert [f["h"] for f in m["fresh"]] == [.001, .0005]
            assert max(max(f["error"]) for f in m["fresh"]) < 1e-6
        print(q["name"], q["step_error"], max(map(max,q["boundary"])), q["cuts"],
              [p["relative"] for p in q["probes"]], [m["relative"] for m in q["meshes"]])
    report = dict(python=platform.python_version(), ocp=OCP.__version__, cq=cq.__version__,
                  numpy=np.__version__, rows=rows, solids=solids)
    OUT.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf8")

"""Independent OCCT motion and STEP checks for the Rust angular tests."""
from pathlib import Path
import hashlib
import json
import math
import platform
import re

import cadquery as cq
import numpy as np
import OCP

ROOT = Path("target/occt_inner")
OUT = Path("docs/results/occt_inner/fixtures/angular126.json")
W = np.array([.6, -.3, .4])
ALPHA = np.array([-.2, .35, .1])
V = np.array([.2, .5, -.6])
A = np.array([-.25, .1, .4])
ZERO = (0., 0., 0.)


def reference(name):
    s = cq.Solid
    if name == "box":
        shape = s.makeBox(11, 8, 6)
    elif name == "sphere":
        shape = s.makeSphere(4, angleDegrees1=-90)
    elif name == "cylinder":
        shape = s.makeCylinder(5, 9)
    elif name == "cone":
        shape = s.makeCone(5, 2, 9)
    elif name == "torus":
        shape = s.makeTorus(7, 2)
    elif name == "rounded":
        shape = cq.Workplane().box(11, 8, 6, centered=False).edges().fillet(1.2).val()
    elif name == "drilled":
        shape = s.makeBox(11, 8, 6).cut(s.makeCylinder(1.5, 9, (4, 3, -1)))
    elif name == "sector":
        shape = s.makeCylinder(12, 14, angleDegrees=137).cut(
            s.makeCylinder(7, 16, (0, 0, -1)))
    else:
        raise ValueError(name)
    return shape.translate((1.25, -3.5, 2))


def facts(shape):
    return dict(valid=shape.isValid(), solids=len(shape.Solids()), shells=len(shape.Shells()),
                volume=shape.Volume(), area=shape.Area(), centroid=list(shape.Center().toTuple()))


def sample(source, target):
    shell, = target.Shells()
    points = [v.Center() for v in source.Vertices()]
    points.extend(e.positionAt(t) for e in source.Edges()
                  if e.Length() > 1.e-8 for t in [.125, .375, .625, .875])
    return [shell.distance(cq.Vertex.makeVertex(*p.toTuple())) for p in points]


def measure(name, t):
    # One axis-angle exponential. Neither kernel provides the other's geometry.
    shape = reference(name)
    angle = W*t + ALPHA*(.5*t*t)
    if t:
        shape = shape.rotate(ZERO, tuple(angle), math.degrees(np.linalg.norm(angle)))
        shape = shape.translate(tuple(V*t + A*(.5*t*t)))
    assert shape.isValid() and len(shape.Solids()) == 1
    return np.array([shape.Volume(), *shape.Center().toTuple()])


def case(name, n, peak, volume, centroid):
    path = ROOT / "spin126" / (name + ".step")
    shape = cq.importers.importStep(str(path)).val()
    ref = reference(name)
    src, dst = facts(ref), facts(shape)
    assert all(f["valid"] and f["solids"] == f["shells"] == 1 for f in (src, dst)), name
    boundary = [sample(ref, shape), sample(shape, ref)]
    errors = [abs(src[k]/dst[k]-1) for k in ["volume", "area"]]
    cuts = [shape.cut(ref).Volume(), ref.cut(shape).Volume()]
    c = np.array(src["centroid"])
    step_center = float(np.linalg.norm(c - dst["centroid"]))
    mesh = np.column_stack((volume, centroid))
    expected = np.array([c, V+np.cross(W, c),
                         A+np.cross(ALPHA, c)+np.cross(W, np.cross(W, c))])
    probes = []
    for h in [0.004, 0.002]:
        vals = np.stack([measure(name, i*h) for i in [-2, -1, 0, 1, 2]])
        a, b, z, d, e = vals
        fd = np.stack((z, (a-8*b+8*d-e)/(12*h), (-a+16*b-30*z+16*d-e)/(12*h*h)))
        delta = np.linalg.norm(mesh[:, 1:] - fd[:, 1:], axis=1)
        analytic = np.linalg.norm(fd[:, 1:] - expected, axis=1)
        probes.append(dict(h=h, samples=vals.tolist(), fd=fd.tolist(),
                           mesh_gap=delta.tolist(), reference_gap=analytic.tolist()))
    ok = (max(map(max, boundary)) < 1e-6 and max(map(abs, cuts)) < 1e-6
          and step_center < 1e-7 and max(errors) < 1e-8
          and max(peak) < 1e-9 and max(map(abs, volume[1:])) < 1e-8
          and abs(volume[0]/src["volume"]-1) < 0.0003
          and all(max(p["mesh_gap"]) < 0.0003 and max(p["reference_gap"]) < 1e-7
                  and max(abs(row[0]) for row in p["fd"][1:]) < 1e-5 for p in probes))
    print(name, ok, errors, list(map(max,boundary)), cuts, max(p["mesh_gap"] for p in probes))
    return dict(name=name, ok=ok, nodes=n, peak=peak, mesh=mesh.tolist(),
                reference=src, step=dst, sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                step_relative=errors, center_error=step_center, boundary=boundary,
                cuts=cuts, expected=expected.tolist(), probes=probes)


def sweep(log):
    matches = re.findall(r"sweep=(\S+) h=(\S+) peak=(.+?) volume=(.+)", log)
    assert len(matches) == 4
    rust = [dict(gauge=float(g), h=float(h), peak=json.loads(p), volume=json.loads(v))
            for g, h, p, v in matches]
    assert len({(r["gauge"], r["h"]) for r in rust}) == 4
    assert all(max(r["peak"]) < 1e-6 for r in rust)
    volumes = np.array([r["volume"] for r in rust])
    assert np.max(np.ptp(volumes, axis=0)) < 1.e-8
    results = []
    exact = 665*np.array([math.radians(137), .45, -.32])
    for h in [.02, .01]:
        values = []
        for t in [-h, 0., h]:
            end = 137 + math.degrees(.45*t-.16*t*t)
            shape = cq.Solid.makeCylinder(12, 14, angleDegrees=end).cut(
                cq.Solid.makeCylinder(7, 16, (0, 0, -1)))
            shape = shape.rotate(ZERO, (1., 0., 0.), math.degrees(.3*t))
            assert shape.isValid() and len(shape.Solids()) == 1
            values.append(shape.Volume())
        a, b, c = values
        fd = np.array([b, (c-a)/(2*h), (a+c-2*b)/h**2])
        assert max(abs(fd-exact)) < 1e-6
        delta = np.max(abs(volumes/fd-1), axis=0)
        assert max(delta) < 1e-4
        results.append(dict(h=h, volumes=values, fd=fd.tolist(), relative=delta.tolist()))
    return dict(native=rust, exact=exact.tolist(), occt=results)


if __name__ == "__main__":
    raw = (ROOT/"stbig126.log").read_bytes()
    log = raw.decode("utf-16" if raw.startswith(b"\xff\xfe") else "utf-8-sig")
    lines = re.findall(r"angular=(\w+) nodes=(\d+) peak=(.+?) volume=(.+?) centroid=(.*)", log)
    assert len(lines) == len(set(row[0] for row in lines)) == 8
    data = [case(name, int(n), *map(json.loads, rest)) for name, n, *rest in lines]
    result = dict(python=platform.python_version(), ocp=OCP.__version__, cadquery=cq.__version__,
                  numpy=np.__version__, cases=data, sweep=sweep(log))
    OUT.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf8")
    assert all(row["ok"] for row in data)

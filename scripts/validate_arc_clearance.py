"""A clear drill near the circular part of a vertically rounded plate."""
import argparse
from itertools import product
import json
import math
from pathlib import Path
import random
import resource
import tempfile

import cadquery as cq
import torch
import solidgrad as dc
import validate_plate_finishes as plate
from validate_pattern_rims import MIX, header

NAMES = ("bore", "corner", "x", "y", "yaw", "shift")
NOMINAL = [(1.,)*4]


def spec(R, r, angle, gap, yaw, shift, code):
    a = math.radians(angle)
    x, y = (R-(R-r-gap)*v for v in (math.cos(a), math.sin(a)))
    q = [r, R, 12.-x if code&1 else x, 12.-y if code&2 else y, yaw, shift]
    return dict(q=q, angle=angle, gap=gap, code=code)


def specs(reserved=False):
    if reserved:
        draw = random.Random(943103).uniform
        for i in range(16):
            yield spec(draw(2.7, 3.3), draw(.8, 1.2), draw(25., 65.), 10.**draw(-4., -1.),
                       draw(10., 55.), draw(-6., 6.), i%4)
    else:
        for a, g, code in product((30., 45., 60.), (.1, .001, 1e-5), range(4)):
            yield spec(3., 1., a, g, 0., 0., code)


def offsets():
    # Include the midpoint of a 48-segment interval and off-grid stock poses.
    for i, (a, gap) in enumerate(product((32., 33.75, 41., 49., 56.25, 58.), (.01, .001, 1e-5))):
        yield spec(3., 1., a, gap, 22., -2., i%4)


def steps(s):
    h = min(1e-5, s["gap"]/10.)
    return h, h/2.


def plan(s):
    m = dc.Model()
    r, R, x, y, yaw, shift = [m.param(name, value) for name, value in zip(NAMES, s["q"], strict=True)]
    stock = m.cube(12., 12., 10.).fillet_edges(R, direction=(0., 0., 1.))
    plate = stock-m.cylinder(r, 12.).translate(x, y, -1.)
    return m.compile(plate.rotate(0., 0., yaw).translate(shift, 0., 0.))


def target(s, q):
    r, R = q[:2]
    return 10.*(144.-(4.-math.pi)*R*R-math.pi*r*r), [-20.*math.pi*r, -20.*(4.-math.pi)*R, 0., 0., 0., 0.]


def moments(q):
    r, R, x, y, yaw, shift = q
    a = 10.*(144.-(4.-math.pi)*R**2)
    b = 10.*math.pi*r**2
    u, v = 6.*a-x*b, 6.*a-y*b
    c, s = torch.cos(torch.deg2rad(yaw)), torch.sin(torch.deg2rad(yaw))
    return torch.stack((a-b, u*c-v*s+shift*(a-b), u*s+v*c, 5.*(a-b)))


def reference(s, q):
    r, R, x, y, yaw, shift = q
    stock = cq.Workplane("XY").box(12., 12., 10., centered=False).edges("|Z").fillet(R).val()
    body = stock.cut(cq.Solid.makeCylinder(r, 12., (x, y, -1.)))
    return body.rotate((0., 0., 0.), (0., 0., 1.), yaw).translate((shift, 0., 0.))


def profile(shape, s, q, expected):
    r, R, x, y, yaw, shift = q
    info = plate.describe(shape, expected)
    body = shape.translate((-shift, 0., 0.)).rotate((0., 0., 0.), (0., 0., 1.), -yaw)
    arcs = [e for e in body.Edges() if e.geomType() == "CIRCLE"]
    errors = []
    for z in (0., 10.):
        for u, v, radius, length in [(x, y, r, math.tau*r)] + [
                (i, j, R, .5*math.pi*R) for i, j in product((R, 12.-R), repeat=2)]:
            matches = [e for e in arcs if abs(e.radius()-radius) < 1e-7
                       and math.dist(e.arcCenter().toTuple(), (u, v, z)) < 1e-7]
            errors.append(abs(sum(e.Length() for e in matches)-length))
        errors.append(float(body.isInside((x, y, z), 1e-8)))
    info.update(profile=max(errors), areas=sorted((f.geomType(), f.Area()) for f in shape.Faces()))
    return info


def geometry(row, p, path):
    t = p.initial_theta(dtype=torch.float64)
    v, f, n, a, _, _ = p.forward_with_normals(t, circle_segments=24, mesh_dtype=t.dtype)
    row["coarse"] = plate.measure(v.detach(), f, n.detach(), a)
    plate.edit(row, p, NOMINAL[0], path, target=target, reference=reference, profile=profile)
    e, = row["edits"]
    mass = p.plate_moments(t, circle_segments=48)
    row["jac"] = [torch.autograd.grad(u, t, retain_graph=True)[0].tolist() for u in mass]
    row["ok"] = good(row)


def good(row):
    e, = row["edits"]
    q = torch.tensor(e["q"], dtype=torch.float64)
    jac = torch.autograd.functional.jacobian(moments, q)
    return (plate.valid(row["coarse"]) and plate.good(e)
            and math.dist(e["mass"], moments(q).tolist()) < 1e-7
            and all(math.dist(a,b) < 1e-7 for a,b in zip(row["jac"], jac.tolist(), strict=True))
            and all(e[k]["kinds"] == {"CYLINDER": 5, "PLANE": 6} and e[k]["error"] < 1e-8
                    and math.dist(e[k]["centroid"], e["reference"]["centroid"]) < 1e-7
                    for k in ("direct", "captured")))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("mode", choices=["geometry", "motion"])
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--reserved", action="store_true")
    mode.add_argument("--offset", action="store_true")
    args = parser.parse_args()
    data = dict(**header(), mode=args.mode, reserved=args.reserved, rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for i, s in enumerate(offsets() if args.offset else specs(args.reserved)):
            row = dict(spec=s, edits=[], ok=False)
            data["rows"].append(row)
            try:
                p = plan(s)
                if args.mode == "motion":
                    plate.motion(row, p, target=target, reference=reference, names=NAMES, mix=MIX,
                                 steps=steps(s))
                else:
                    geometry(row, p, Path(tmp)/"plate.step")
            except Exception as exc:
                row.update(error=repr(exc)[:450], ok=False)
            print(i, row["ok"], row.get("error", ""), flush=True)
            data["rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            tmpfile = args.output.with_suffix(".tmp")
            tmpfile.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
            tmpfile.replace(args.output)

"""Select one opening of a certified pattern, independent of drilling order."""
import argparse
import json
import math
from pathlib import Path
import random
import resource
import tempfile

import cadquery as cq
import torch
import solidgrad as dc

from check_bore_geometry import geometry

from probe_pattern_rims import CENTERS, RADII, cases, describe, header
import validate_plate_finishes as plate

NAMES = ("r0", "r1", "r2", "size", "yaw", "shift")
MIX = (.3, -.4, .6, -.35, .7, .45)
EDITS = [(1.,)*4] + [tuple(f if i == j else 1. for i in range(4)) for j in range(4) for f in (.98, 1.02)]


def specs(reserved=False):
    draw = random.Random(923021).uniform
    for i, s in enumerate(cases()):
        if reserved:
            centers = [[x+draw(-.7, .7), y+draw(-.7, .7)] for x, y in CENTERS]
            q = [draw(1., 1.7) for _ in range(3)] + [draw(.2, .65), draw(10., 55.), draw(-6., 6.)]
            yield dict(s, centers=centers, q=q, z=0. if i%2 else 10., reverse=bool(i%4 >= 2))
        else:
            for z in (10., 0.):
                for reverse in (False, True):
                    yield dict(s, centers=list(map(list, CENTERS)), q=[*RADII, .35, 0., 0.], z=z, reverse=reverse)


def order(s):
    return range(2, -1, -1) if s["reverse"] else range(3)


def plan(s):
    m = dc.Model()
    q = [m.param(k, x) for k, x in zip(NAMES, s["q"], strict=True)]
    plate = m.cube(20., 15., 10.)
    if s["rounded"]:
        plate = plate.fillet_edges(1.5, direction=(0., 0., 1.))
    for i in order(s):
        plate = plate-m.cylinder(q[i], 12.).translate(*s["centers"][i], -1.)
    j = s["pick"]
    x, y = s["centers"][j]
    finish = plate.fillet_edges if s["style"] == "fillet" else plate.chamfer_edges
    part = finish(q[3], near=(*s.get("near", (x+s["q"][j], y)), s["z"]))
    p = m.compile(part.rotate(0., 0., q[4]).translate(q[5], 0., 0.))
    if tuple(p.param_names) != NAMES:
        raise ValueError(p.param_names)
    return p


def target(s, q):
    j, c = s["pick"], q[3]
    a, b = (.5, 1./3.) if s["style"] == "chamfer" else (1.-math.pi/4., 5./3.-math.pi/2.)
    stock = 3000.-(10.*(4.-math.pi)*1.5**2 if s["rounded"] else 0.)
    v = stock-10.*math.pi*sum(r*r for r in q[:3])-math.pi*c*c*(2.*q[j]*a+b*c)
    rates = [-20.*math.pi*r for r in q[:3]]
    rates[j] -= math.pi*c*c*2.*a
    return v, [*rates, -math.pi*c*(4.*q[j]*a+3.*b*c), 0., 0.]


def reference(s, q):
    stock = cq.Workplane("XY").box(20., 15., 10., centered=False)
    if s["rounded"]:
        stock = stock.edges("|Z").fillet(1.5)
    body = stock.val()
    for i in order(s):
        body = body.cut(cq.Solid.makeCylinder(q[i], 12., (*s["centers"][i], -1.)))
    pt = (*s["centers"][s["pick"]], s["z"])
    edge, = [e for e in body.Edges() if e.geomType() == "CIRCLE" and math.dist(e.Center().toTuple(), pt) < 1e-7]
    body = body.fillet(q[3], [edge]) if s["style"] == "fillet" else body.chamfer(q[3], None, [edge])
    return body.rotate((0., 0., 0.), (0., 0., 1.), q[4]).translate((q[5], 0., 0.))


def profile(shape, s, q, expected, *, radii=None):
    if radii is None:
        radii = q[:3]
    info = describe(shape, expected)
    local = shape.translate((-q[5], 0., 0.)).rotate((0., 0., 0.), (0., 0., 1.), -q[4])
    j = s["pick"]
    spec = dict(radius=radii[j], size=q[3], cap=s["z"], center=s["centers"][j], treatment=s["style"])
    errors = [geometry(local, expected, spec)["profile_error"]]
    for i, xy in enumerate(s["centers"]):
        if i == j:
            continue
        for z in (0., 10.):
            length = sum(e.Length() for e in local.Edges() if e.geomType() == "CIRCLE" and
                         abs(e.radius()-radii[i]) < 1e-7 and math.dist(e.arcCenter().toTuple(), (*xy, z)) < 1e-7)
            errors.append(abs(length-math.tau*radii[i]))
    info.update(profile=max(errors), areas=sorted((f.geomType(), f.Area()) for f in local.Faces()))
    return info


def edit(row, p, factors, path):
    plate.edit(row, p, factors, path, target=target, reference=reference, profile=profile)


def motion(row, p):
    plate.motion(row, p, target=target, reference=reference, names=NAMES, mix=MIX)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("mode", choices=["nominal", "geometry", "motion"])
    parser.add_argument("--reserved", action="store_true")
    args = parser.parse_args()
    data = dict(**header(), mode=args.mode, reserved=args.reserved, rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for i, s in enumerate(specs(args.reserved)):
            row = dict(spec=s, edits=[], ok=False)
            data["rows"].append(row)
            try:
                p = plan(s)
                if args.mode == "motion":
                    motion(row, p)
                else:
                    for factors in EDITS if args.mode == "geometry" else EDITS[:1]:
                        edit(row, p, factors, Path(tmp)/"plate.step")
                    row["ok"] = all(map(plate.good, row["edits"]))
            except Exception as exc:
                row.update(error=repr(exc)[:450], ok=False)
            print(i, row["ok"], row.get("error", ""), flush=True)
            data["rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            tmpfile = args.output.with_suffix(".tmp")
            tmpfile.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
            tmpfile.replace(args.output)

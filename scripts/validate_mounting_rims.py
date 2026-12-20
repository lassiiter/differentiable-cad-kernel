"""Three editable through holes with independent treatments and two feature orders."""
import argparse
from itertools import product
import json
import math
from pathlib import Path
import random
import resource
import tempfile

import cadquery as cq
import solidgrad as dc

from check_bore_geometry import geometry
from probe_pattern_rims import CENTERS, RADII, describe, header
import validate_plate_finishes as plate

NAMES = ("r0", "r1", "r2", "size0", "size1", "size2", "yaw", "shift")
MIX = (.3, -.4, .6, -.35, .7, .45, -.5, .25)
EDITS = [(1.,)*6] + [tuple(f if i == j else 1. for i in range(6)) for j in range(6) for f in (.98, 1.02)]
STYLES = [["chamfer"]*3, ["fillet"]*3, ["chamfer", "fillet", "chamfer"]]


def specs(reserved=False):
    if reserved:
        draw = random.Random(953241).uniform
        for i in range(12):
            q = [draw(1., 1.6) for _ in range(3)] + [draw(.2, .5) for _ in range(3)] + [draw(10., 55.), draw(-6., 6.)]
            yield dict(rounded=bool(i&1), low=bool(i&2), styles=STYLES[i%3], reverse=i >= 6, q=q)
    else:
        for rounded, low, styles, reverse in product((False, True), (False, True), STYLES, (False, True)):
            yield dict(rounded=rounded, low=low, styles=styles, reverse=reverse, q=[*RADII, .3, .35, .4, 0., 0.])


def sequence(s):
    for j in (reversed(range(3)) if s["reverse"] else range(3)):
        yield j, (0. if s["low"] and j == 1 else 10.), s["styles"][j]


def plan(s):
    m = dc.Model()
    q = [m.param(name, x) for name, x in zip(NAMES, s["q"], strict=True)]
    part = m.cube(20., 15., 10.)
    if s["rounded"]:
        part = part.fillet_edges(1.5, direction=(0., 0., 1.))
    for j, (x, y) in enumerate(CENTERS):
        part = part-m.cylinder(q[j], 12.).translate(x, y, -1.)
    for j, z, style in sequence(s):
        x, y = CENTERS[j]
        method = part.fillet_edges if style == "fillet" else part.chamfer_edges
        part = method(q[j+3], near=(x+s["q"][j], y, z))
    p = m.compile(part.rotate(0., 0., q[6]).translate(q[7], 0., 0.))
    if tuple(p.param_names) != NAMES:
        raise ValueError(p.param_names)
    return p


def target(s, q):
    v = 3000.-10.*(4.-math.pi)*1.5**2*s["rounded"]
    rates = [0.]*len(q)
    for j, style in enumerate(s["styles"]):
        r, c = q[j], q[j+3]
        a, b = (.5, 1./3.) if style == "chamfer" else (1.-math.pi/4., 5./3.-math.pi/2.)
        v -= math.pi*(10.*r*r+c*c*(2.*r*a+b*c))
        rates[j] = -math.pi*(20.*r+2.*c*c*a)
        rates[j+3] = -math.pi*c*(4.*r*a+3.*c*b)
    return v, rates


def reference(s, q):
    stock = cq.Workplane("XY").box(20., 15., 10., centered=False)
    if s["rounded"]:
        stock = stock.edges("|Z").fillet(1.5)
    body = stock.val()
    for j, xy in enumerate(CENTERS):
        body = body.cut(cq.Solid.makeCylinder(q[j], 12., (*xy, -1.)))
    for j, z, style in sequence(s):
        pt = (*CENTERS[j], z)
        edge, = [e for e in body.Edges() if e.geomType() == "CIRCLE" and math.dist(e.Center().toTuple(), pt) < 1e-7]
        size = q[j+3]
        body = body.fillet(size, [edge]) if style == "fillet" else body.chamfer(size, None, [edge])
    return body.rotate((0., 0., 0.), (0., 0., 1.), q[6]).translate((q[7], 0., 0.))


def profile(shape, s, q, expected):
    info = describe(shape, expected)
    local = shape.translate((-q[7], 0., 0.)).rotate((0., 0., 0.), (0., 0., 1.), -q[6])
    errors = []
    for j, z, style in sequence(s):
        spec = dict(center=CENTERS[j], radius=q[j], size=q[j+3], cap=z, treatment=style)
        errors.append(geometry(local, expected, spec)["profile_error"])
    info.update(profile=max(errors), areas=sorted((f.geomType(), f.Area()) for f in local.Faces()))
    return info


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("mode", choices=["nominal", "geometry", "motion"])
    parser.add_argument("--reserved", action="store_true")
    args = parser.parse_args()
    data = dict(**header(), mode=args.mode, reserved=args.reserved, rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)/"mount.step"
        for i, s in enumerate(specs(args.reserved)):
            row = dict(spec=s, edits=[], ok=False)
            data["rows"].append(row)
            try:
                p = plan(s)
                if args.mode == "motion":
                    plate.motion(row, p, target=target, reference=reference, names=NAMES, mix=MIX)
                else:
                    for factors in EDITS if args.mode == "geometry" else EDITS[:1]:
                        plate.edit(row, p, factors, path, target=target, reference=reference, profile=profile)
                    row["ok"] = all(map(plate.good, row["edits"]))
            except Exception as exc:
                row.update(error=repr(exc)[:450], ok=False)
                if args.mode == "nominal" and isinstance(exc, dc.SolidGradError):
                    try:
                        p.export_step(s["q"], path)
                    except dc.SolidGradError as direct:
                        row["direct_error"] = repr(direct)[:450]
            print(i, row["ok"], row.get("error", ""), flush=True)
            data["rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            tmpfile = args.output.with_suffix(".tmp")
            tmpfile.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
            tmpfile.replace(args.output)

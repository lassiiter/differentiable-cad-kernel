"""Drill near a rounded plate corner while the full supports intersect."""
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
from validate_pattern_rims import EDITS, MIX, header, profile as pattern_profile

NAMES = ("bore", "corner", "location", "size", "yaw", "shift")


def specs(reserved=False, four=False):
    styles = ("chamfer", "fillet")
    if reserved:
        draw = random.Random(932119).uniform
        for i in range(16):
            R, r, delta, alpha = draw(1.3, 1.7), draw(1., 1.4), draw(-.45, .1), draw(32., 58.)
            q = [r, R, R+r+delta, draw(.2, .45), draw(10., 55.), draw(-6., 6.)]
            yield dict(q=q, z=0. if i&1 else 10., style=styles[bool(i&2)],
                       ray=[R, alpha, i//4], four=False, pick=0, reverse=False)
        return
    distances = [3., 3.5]+[1.5+(2.75+delta)/math.sqrt(2.) for delta in (-.01, -.001, 0., .001)]
    for d, z, style in product(distances[:1] if four else distances, (10., 0.), styles):
        for j, rev in product(range(4) if four else (0,), (False, True) if four else (False,)):
            yield dict(q=[1.25, 1.5, d, .35, 0., 0.], z=z, style=style, ray=None,
                       four=four, pick=j, reverse=rev)


def timed_specs():
    yield from specs()
    yield from specs(four=True)


def centers(s, q):
    d = q[2]
    if s["ray"]:
        origin, angle, code = s["ray"]
        # The initial ray stays fixed during independent corner-radius edits.
        x = origin+d*math.cos(math.radians(angle))
        y = origin+d*math.sin(math.radians(angle))
        return [(12.-x if code&1 else x, 12.-y if code&2 else y)]
    return [(d, d), (12.-d, d), (d, 12.-d), (12.-d, 12.-d)] if s["four"] else [(d, d)]


def plan(s, plain=False):
    m = dc.Model()
    q = [m.param(name, x) for name, x in zip(NAMES, s["q"], strict=True)]
    stock = m.cube(12., 12., 10.).fillet_edges(q[1], direction=(0., 0., 1.))
    pts = centers(s, q)
    for x, y in (reversed(pts) if s["reverse"] else pts):
        stock = stock-m.cylinder(q[0], 12.).translate(x, y, -1.)
    if not plain:
        x, y = centers(s, s["q"])[s["pick"]]
        method = stock.fillet_edges if s["style"] == "fillet" else stock.chamfer_edges
        stock = method(q[3], near=(x+s["q"][0], y, s["z"]))
    return m.compile(stock.rotate(0., 0., q[4]).translate(q[5], 0., 0.))


def target(s, q, plain=False):
    r, R, _, c, _, _ = q
    n = 4 if s["four"] else 1
    a, b = (.5, 1./3.) if s["style"] == "chamfer" else (1.-math.pi/4., 5./3.-math.pi/2.)
    if plain:
        c = 0.
    v = 10.*(144.-(4.-math.pi)*R*R-n*math.pi*r*r)-math.pi*c*c*(2.*r*a+c*b)
    return v, [-20.*n*math.pi*r-2.*math.pi*c*c*a, -20.*(4.-math.pi)*R, 0.,
               -math.pi*c*(4.*r*a+3.*b*c), 0., 0.]


def reference(s, q, plain=False):
    body = cq.Workplane("XY").box(12., 12., 10., centered=False).edges("|Z").fillet(q[1]).val()
    pts = centers(s, q)
    for x, y in (reversed(pts) if s["reverse"] else pts):
        body = body.cut(cq.Solid.makeCylinder(q[0], 12., (x, y, -1.)))
    if not plain:
        pt = (*pts[s["pick"]], s["z"])
        edge, = [e for e in body.Edges() if e.geomType() == "CIRCLE" and math.dist(e.Center().toTuple(), pt) < 1e-7]
        body = body.fillet(q[3], [edge]) if s["style"] == "fillet" else body.chamfer(q[3], None, [edge])
    return body.rotate((0., 0., 0.), (0., 0., 1.), q[4]).translate((q[5], 0., 0.))


def profile(shape, s, q, expected):
    pts = centers(s, q)
    return pattern_profile(shape, dict(s, centers=pts), q, expected, radii=[q[0]]*len(pts))


def control(s):
    p = plan(s, plain=True)
    t = p.initial_theta(dtype=torch.float64)
    q = t.tolist()
    expected, rates = target(s, q, plain=True)
    mass = p.plate_moments(t, circle_segments=48)
    return dict(q=q, native=mass.tolist(), rates=torch.autograd.grad(mass[0], t)[0].tolist(),
                expected=expected, slopes=rates,
                reference=plate.describe(reference(s, q, plain=True), expected))


def edit(row, p, factors, path):
    plate.edit(row, p, factors, path, target=target, reference=reference, profile=profile)


def motion(row, p):
    plate.motion(row, p, target=target, reference=reference, names=NAMES, mix=MIX)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("mode", choices=["nominal", "geometry", "motion"])
    parser.add_argument("--reserved", action="store_true")
    parser.add_argument("--four", action="store_true")
    args = parser.parse_args()
    data = dict(**header(), mode=args.mode, reserved=args.reserved, rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for i, s in enumerate(specs(args.reserved, args.four)):
            row = dict(spec=s, edits=[], ok=False)
            data["rows"].append(row)
            try:
                p = plan(s)
                if args.mode == "motion":
                    motion(row, p)
                else:
                    row["plain"] = control(s)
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

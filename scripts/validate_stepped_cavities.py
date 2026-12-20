"""Full volume and first-moment checks on parallel blind and stepped cuts."""
import argparse
import json
import math
from pathlib import Path
import random
import tempfile

import cadquery as cq
import solidgrad as dc
import numpy as np
import torch

import probe_counterbores as pilot
import validate_plate_finishes as plate

NAMES = (*pilot.NAMES, "slide", "tilt", "shift")
MIX = (.3, -.4, .6, -.35, .7, .45)
CENTERS = ((5., 6.), (15., 9.))


def cases(reserved=False, confirmation=False):
    if reserved:
        draw = random.Random(963527 if confirmation else 963481).uniform
        for s in pilot.cases():
            q = [draw(1., 1.6), draw(2.2, 3.2), draw(1., 7.), draw(-.5, .5), draw(-60., 60.), draw(-6., 6.)]
            yield dict(**s, blind=False, q=q)
        return
    for blind in (False, True):
        for s in pilot.cases():
            if blind and s["reverse"]:
                continue
            yield dict(**s, blind=blind, q=[*pilot.INITIAL, 0., 17., 2.][int(blind):])


def edits(s):
    n = 3-int(s["blind"])
    yield (1.,)*(n+1)
    for j in range(n):
        for scale in (.98, 1.02):
            yield tuple(scale if i == j else 1. for i in range(n+1))


def tools(s, q):
    R, d, u = q[-5:-2]
    for x, y in CENTERS[:s["count"]]:
        cuts = [(R, d+1., (x+u, y, -1. if s["low"] else 10.-d))]
        if not s["blind"]:
            cuts.insert(0, (q[0], 12., (x+u, y, -1.)))
        yield from (reversed(cuts) if s["reverse"] else cuts)


def plan(s):
    m = dc.Model()
    names = NAMES[int(s["blind"]):]
    q = [m.param(name, x) for name, x in zip(names, s["q"], strict=True)]
    part = m.cube(20., 15., 10.)
    if s["rounded"]:
        part = part.fillet_edges(1.5, direction=(0., 0., 1.))
    for r, h, xyz in tools(s, q):
        part = part - m.cylinder(r, h).translate(*xyz)
    p = m.compile(part.rotate(q[-2], 0., 0.).translate(0., q[-1], 0.))
    assert tuple(p.param_names) == names
    return p


def reference(s, q):
    stock = cq.Workplane("XY").box(20., 15., 10., centered=False)
    if s["rounded"]:
        stock = stock.edges("|Z").fillet(1.5)
    body = stock.val()
    for r, h, xyz in tools(s, q):
        body = body.cut(cq.Solid.makeCylinder(r, h, xyz))
    return body.rotate((0., 0., 0.), (1., 0., 0.), q[-2]).translate((0., q[-1], 0.))


def exact(s, q):
    """Outer products of signed volumes with centers. Differentiate each factor."""
    r, R, d, u, tilt, shift = ([0.] if s["blind"] else [])+list(q)
    dr, dR, dd, du, da, db = np.eye(6)
    m = np.array([1., 10., 7.5, 5.])*(3000.-10.*(4.-np.pi)*1.5**2*s["rounded"])
    jac = np.zeros((4, 6))
    sign = 1. if s["low"] else -1.
    for x, y in CENTERS[:s["count"]]:
        for radius, length, z, gradient, dl in (
                (r, 10.-d, 5.+sign*d/2., dr, -dd),
                (R, d, 5.-sign*(10.-d)/2., dR, dd)):
            v = np.pi*radius**2*length
            dv = np.pi*(2.*radius*length*gradient+radius**2*dl)
            xyz = np.array([1., x+u, y, z])
            m -= v*xyz
            jac -= np.outer(xyz, dv)
            jac[1] -= v*du
            jac[3] -= v*sign*dd/2.
    a = math.radians(tilt)
    rot = np.array([[math.cos(a), -math.sin(a)], [math.sin(a), math.cos(a)]])
    m[2:] = rot @ m[2:]
    jac[2:] = rot @ jac[2:] + np.outer([-m[3], m[2]], da*np.pi/180.)
    m[2] += shift*m[0]
    jac[2] += shift*jac[0]+m[0]*db
    return m, jac[:, int(s["blind"]):]


def target(s, q):
    m, jac = exact(s, q)
    return float(m[0]), jac[0].tolist()


def profile(shape, s, q, expected):
    info = pilot.describe(shape, expected)
    local = shape.translate((0., -q[-1], 0.)).rotate((0., 0., 0.), (1., 0., 0.), -q[-2])
    R, d, u = q[-5:-2]
    r = 0. if s["blind"] else q[0]
    cap = 0. if s["low"] else 10.
    floor = d if s["low"] else 10.-d
    errors = []
    for x, y in CENTERS[:s["count"]]:
        xy = (x+u, y)
        for radius, end in ((r, 10.-cap), (R, cap)):
            if not radius:
                continue
            wall, = [f for f in local.Faces() if f.geomType() == "CYLINDER"
                     and math.dist(f._geomAdaptor().Location().Coord()[:2], xy) < 1e-7
                     and abs(f._geomAdaptor().Radius()-radius) < 1e-7]
            errors.append(abs(wall.Area()-math.tau*radius*abs(floor-end)))
            for z in (end, floor):
                length = sum(e.Length() for e in wall.Edges() if e.geomType() == "CIRCLE"
                             and math.dist(e.arcCenter().toTuple(), (*xy, z)) < 1e-7
                             and abs(e.radius()-radius) < 1e-7)
                errors.append(abs(length-math.tau*radius))
        pad, = [f for f in local.Faces() if f.geomType() == "PLANE"
                and math.dist(f.Center().toTuple(), (*xy, floor)) < 1e-7]
        errors.extend([abs(pad.Area()-math.pi*(R*R-r*r)), abs(len(pad.Wires())-(1+bool(r)))])
    info.update(profile=max(errors), areas=sorted((f.geomType(), f.Area()) for f in local.Faces()),
                shells=len(local.Shells()))
    return info


def matrix(p, q, n):
    t = torch.tensor(q, dtype=torch.float64, requires_grad=True)
    mass = p.plate_moments(t, circle_segments=n)
    jac = torch.stack([torch.autograd.grad(v, t, retain_graph=True)[0] for v in mass])
    return torch.column_stack((mass, jac)).tolist()


def good(s, e):
    m, jac = exact(s, e["q"])
    ref = np.column_stack((m, jac))
    return (plate.good(e) and all(e[k]["shells"] == 1 for k in ("reference", "direct", "captured"))
            and all(np.max(abs(ref-e[k])/np.maximum(1., abs(ref))) < 1e-7 for k in ("fine", "coarse"))
            and np.max(abs(np.asarray(e["fine"])-e["coarse"])) < 1e-8)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("mode", choices=["geometry", "motion", "nominal"])
    split = parser.add_mutually_exclusive_group()
    split.add_argument("--reserved", action="store_true")
    split.add_argument("--confirmation", action="store_true")
    args = parser.parse_args()
    reserved = args.reserved or args.confirmation
    data = dict(**pilot.header(), mode=args.mode, reserved=reserved, confirmation=args.confirmation, rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for i, s in enumerate(cases(reserved, args.confirmation)):
            row = dict(spec=s, ok=False, edits=[])
            data["rows"].append(row)
            try:
                p = plan(s)
                if args.mode == "motion":
                    k = int(s["blind"])
                    plate.motion(row, p, target=target, reference=reference, names=NAMES[k:], mix=MIX[k:])
                else:
                    for factors in edits(s):
                        plate.edit(row, p, factors, Path(tmp)/"cut.step", target=target,
                                   reference=reference, profile=profile)
                        e = row["edits"][-1]
                        e.update(fine=matrix(p, e["q"], 48), coarse=matrix(p, e["q"], 24))
                        if args.mode == "nominal":
                            break
                    row["ok"] = all(good(s, e) for e in row["edits"])
            except Exception as exc:
                row["error"] = repr(exc)[:400]
            print(i, row["ok"], row.get("error", ""), flush=True)
            scratch = args.output.with_suffix(".tmp")
            scratch.write_text(json.dumps(data, allow_nan=False)+"\n")
            scratch.replace(args.output)

"""Exterior treatments on the straight cap edges of a drilled plate."""
import argparse
from itertools import product
import json
import math
from pathlib import Path
import random
import resource
import tempfile
from time import perf_counter

import cadquery as cq
import torch

import solidgrad as dc
from check_bore_geometry import EDITS
from probe_bore_finish import probe
from probe_bore_rims import describe, header, volume
from probe_paired_motion import mass_errors
from validate_bore_arrays import analytical, measure, valid

NAMES = ("hole", "finish", "angle", "shift")
MIX = (.4, -.6, .7, -.3)
MID = [(10., 0.), (20., 7.5), (10., 15.), (0., 7.5)]


CHAIN_NAMES = ("hole", "corner", "finish", "angle", "shift")
CHAIN_MIX = (.4, .2, -.6, .7, -.3)
CHAIN_EDITS = [(1., 1., 1.)] + [tuple(f if i == j else 1. for i in range(3))
                                for j in range(3) for f in (.98, 1.02)]


def chain_cases(reserved=False):
    rng = random.Random(872431)
    for s in cases(reserved):
        if reserved:
            s["xy"] = [rng.uniform(6., 14.), rng.uniform(5., 10.)]
            s["values"] = [rng.uniform(1.25, 2.), rng.uniform(1.3, 2.2), rng.uniform(.3, 1.1),
                           rng.uniform(10., 55.), rng.uniform(-8., 8.)]
        else:
            s["values"].insert(1, 1.5)
        yield dict(s, chain=True)


def cases(reserved=False):
    rng = random.Random(862193)
    for side, z, style in product(range(4), (10., 0.), ("chamfer", "fillet")):
        for size in ([None] if reserved else [.25, 1.]):
            if reserved:
                xy = [rng.uniform(6., 14.), rng.uniform(5., 10.)]
                q = [rng.uniform(1.2, 2.1), rng.uniform(.25, 1.15), rng.uniform(10., 50.), rng.uniform(-8., 8.)]
            else:
                xy, q = [8., 7.], [2., size, 0., 0.]
            yield dict(side=side, near=[*MID[side], z], style=style, xy=xy, values=q)


def model(s):
    m = dc.Model()
    names = CHAIN_NAMES if s.get("chain") else NAMES
    r, *corner, c, angle, shift = [m.param(k, v) for k, v in zip(names, s["values"], strict=True)]
    plate = m.cube(20., 15., 10.)
    if corner:
        plate = plate.fillet_edges(corner[0], direction=(0., 0., 1.))
    plate = plate - m.cylinder(r, 12.).translate(*s["xy"], -1.)
    blend = plate.fillet_edges if s["style"] == "fillet" else plate.chamfer_edges
    p = m.compile(blend(c, near=s["near"]).rotate(angle, 0., 0.).translate(0., shift, 0.))
    if tuple(p.param_names) != names:
        raise ValueError(p.param_names)
    return p


def closed(s, q):
    if s.get("chain"):
        r, radius, c = q[:3]
        pi = math.pi
        k = 4.-pi
        perimeter = 70.-2.*k*radius
        a, b = (.5, 1./3.) if s["style"] == "chamfer" else (1.-pi/4., 5./3.-pi/2.)
        v = (300.-k*radius**2-pi*r*r)*10.-perimeter*a*c*c+pi*b*c**3
        return v, [-20.*pi*r, -20.*k*radius+2.*k*a*c*c, -2.*perimeter*a*c+3.*pi*b*c*c, 0., 0.]
    r, c = q[:2]
    length = 20. if s["side"] % 2 == 0 else 15.
    factor = length * (.5 if s["style"] == "chamfer" else 1.-math.pi/4.)
    return 3000.-10.*math.pi*r*r-factor*c*c, [-20.*math.pi*r, -2.*c*factor, 0., 0.]


def reference(s, q):
    r, *corner, c, angle, shift = q
    stock = cq.Workplane("XY").box(20., 15., 10., centered=False)
    base = stock.edges("|Z").fillet(corner[0]).val() if corner else stock.val()
    body = base.cut(cq.Solid.makeCylinder(r, 12., (*s["xy"], -1.)))
    edge, = [e for e in body.Edges() if e.geomType() == "LINE"
             and math.dist(e.Center().toTuple(), s["near"]) < 1e-8]
    part = body.fillet(c, [edge]) if s["style"] == "fillet" else body.chamfer(c, None, [edge])
    return part.rotate((0., 0., 0.), (1., 0., 0.), angle).translate((0., shift, 0.))


def profile(shape, s, q, target):
    info = describe(shape, target)
    r, *corner, c, angle, shift = q
    local = shape.translate((0., -shift, 0.)).rotate((0., 0., 0.), (1., 0., 0.), -angle)
    cylinders = [f for f in local.Faces() if f.geomType() == "CYLINDER"]
    wall, = [f for f in cylinders if abs(f._geomAdaptor().Axis().Direction().Z()) > .99
             and math.dist(f._geomAdaptor().Location().Coord()[:2], s["xy"]) < 1e-7]
    g = wall._geomAdaptor()
    errs = [abs(g.Radius()-r), math.dist(g.Location().Coord()[:2], s["xy"]),
            abs(abs(g.Axis().Direction().Z())-1.)]
    for z in (0., 10.):
        arcs = [e for e in wall.Edges() if e.geomType() == "CIRCLE" and abs(e.radius()-r) < 1e-7
                and abs(e.startPoint().z-z) < 1e-7 and abs(e.endPoint().z-z) < 1e-7]
        errs.append(abs(sum(e.Length() for e in arcs)-math.tau*r))
    if corner:
        return dict(info, profile=max(*errs, chain_profile(local, s, corner[0], c)))
    # Both long edges of the strip must have the intended setback.
    i = s["side"] % 2
    j = 1-i
    length = (20., 15.)[i]
    def inward(x):
        return c if x == 0. else -c
    if s["style"] == "fillet":
        band, = [f for f in cylinders if abs(f._geomAdaptor().Axis().Direction().Z()) < .1]
        surf = band._geomAdaptor()
        errs.extend([abs(surf.Radius()-c), abs(abs(surf.Axis().Direction().Coord()[i])-1.)])
        for k in (j, 2):
            v = s["near"][k]
            errs.append(abs(surf.Location().Coord()[k]-v-inward(v)))
        errs.append(abs(band.Area()-length*math.pi*c/2.))
    else:
        band, = [f for f in local.Faces() if f.geomType() == "PLANE" and .6 < abs(f.normalAt().z) < .8]
        errs.append(abs(band.Area()-math.sqrt(2.)*length*c))
    for k in (j, 2):
        expected = s["near"].copy()
        expected[k] += inward(expected[k])
        errs.append(min(math.dist(e.Center().toTuple(), expected)+abs(e.Length()-length) for e in band.Edges()))
    return dict(info, profile=max(errs))


def chain_profile(local, s, radius, c):
    z = s["near"][2]
    other = 10.-z
    outer = z-c if z else c
    edges = local.Edges()
    errors = []
    # Four outer arcs at each station with the right centers and lengths.
    for x, y in product((radius, 20.-radius), (radius, 15.-radius)):
        for height, r in [(other, radius), (outer, radius), (z, radius-c)]:
            errors.append(min(math.dist(e.arcCenter().toTuple(), (x, y, height))
                              + abs(e.Length()-math.pi*r/2.) + abs(e.radius()-r)
                              for e in edges if e.geomType() == "CIRCLE"))
    for i, mid in enumerate(MID):
        j = 1-i%2
        length = (20., 15.)[1-j]-2.*radius
        for height, d in [(outer, 0.), (z, c)]:
            pt = [*mid, height]
            pt[j] += d if not pt[j] else -d
            errors.append(min(math.dist(e.Center().toTuple(), pt)+abs(e.Length()-length)
                              for e in edges if e.geomType() == "LINE"))
    torus = s["style"] == "fillet"
    for f in local.Faces():
        if f.geomType() == ("TORUS" if torus else "CONE"):
            area = math.pi/2.*c*((radius-c)*math.pi/2.+c) if torus else math.pi/2.*math.sqrt(2.)*c*(radius-c/2.)
            errors.append(abs(f.Area()-area))
    return max(errors)


def edit(s, p, factors, path):
    t = (p.initial_theta().detach()*torch.tensor([*factors, 1., 1.], dtype=torch.float64)).requires_grad_()
    q = t.tolist()
    target, slopes = closed(s, q)
    data = dict(values=q, target=target, slopes=slopes, reference=profile(reference(s, q), s, q, target))
    start = perf_counter()
    v, f, n, a, _, meta = p.forward_with_normals(t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    data["ms"] = 1000.*(perf_counter()-start)
    h = meta.handle
    data.update(mesh=measure(v.detach(), f, n.detach(), a), seeds=h.analytical_seeding_stats(),
                mesh_rates=torch.autograd.grad(volume(v, f), t)[0].tolist())
    raw = p.plate_moments(t, circle_segments=48, pre_captured=h)
    data.update(native=raw.tolist(), rates=torch.autograd.grad(raw[0], t)[0].tolist())
    for label in ("direct", "retained"):
        if label == "direct":
            p.export_step(t, path)
        else:
            path.write_bytes(h.export_step_bytes())
        data[label] = profile(cq.importers.importStep(str(path)).val(), s, q, target)
    return data


def good(s, e):
    v, *m = e["native"]
    kinds = {"PLANE": 6, "CYLINDER": 2} if s["style"] == "fillet" else {"PLANE": 7, "CYLINDER": 1}
    if s.get("chain"):
        kinds = ({"PLANE": 6, "CYLINDER": 9, "TORUS": 4} if s["style"] == "fillet"
                 else {"PLANE": 10, "CYLINDER": 5, "CONE": 4})
    for label in ("reference", "direct", "retained"):
        out = e[label]
        if not (out["valid"] and out["solids"] == 1 and out["kinds"] == kinds
                and out["error"] < 1e-6 and out["profile"] < 1e-7
                and math.dist(out["centroid"], e["reference"]["centroid"]) < 1e-5
                and abs(v/out["volume"]-1.) < 1e-8
                and math.dist([x/v for x in m], out["centroid"]) < 1e-7):
            return False
    return (valid(e["mesh"]) and analytical(e["seeds"])
            and abs(e["mesh"]["signed_mm3"]/e["target"]-1.) < .01
            and all((abs(a/b-1.) < .01 if b else abs(a) < 1e-7)
                    for a, b in zip(e["mesh_rates"], e["slopes"], strict=True))
            and all(abs(a-b)/max(1., abs(b)) < 1e-6 for a, b in zip(e["rates"], e["slopes"], strict=True)))


def motion(row, p):
    s = row["spec"]
    t = p.initial_theta()
    target, slopes = closed(s, t.tolist())
    m = p.plate_moments(t, circle_segments=48)
    grad, = torch.autograd.grad(m@t.new_tensor([1., .04, -.03, .05]), t)
    row["contraction"] = grad.tolist()

    def endpoint(e, x, h):
        e["native"] = h.plate_moments()
        e["reference"] = describe(reference(s, x.tolist()), closed(s, x.tolist())[0])

    names, mix = (CHAIN_NAMES, CHAIN_MIX) if s.get("chain") else (NAMES, MIX)
    probe(row, p, t, target, slopes, names, mix, endpoint=endpoint)
    for test in row["probes"]:
        d = t.new_tensor(mix) if test["name"] == "mixed" else torch.eye(len(t), dtype=t.dtype)[names.index(test["name"])]
        test["slope"] = float(grad@d)/1000.
        if all("reference" in e for e in test["ends"]):
            test["mass_errors"] = list(mass_errors(test))
    row["ok"] = row["ok"] and all(
        "mass_errors" in x and max(x["mass_errors"]) < 1e-6 for x in row["probes"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("mode", choices=["nominal", "geometry", "motion"])
    parser.add_argument("--reserved", action="store_true")
    parser.add_argument("--chain", action="store_true")
    args = parser.parse_args()
    specs, edits = (chain_cases, CHAIN_EDITS) if args.chain else (cases, EDITS)
    data = dict(**header(), cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for i, s in enumerate(specs(args.reserved)):
            row = dict(spec=s, ok=False, edits=[])
            data["rows"].append(row)
            try:
                p = model(s)
                if args.mode == "motion":
                    motion(row, p)
                else:
                    for factors in edits if args.mode == "geometry" else edits[:1]:
                        row["edits"].append(edit(s, p, factors, Path(tmp)/"plate.step"))
                    row["ok"] = all(good(s, e) for e in row["edits"])
            except Exception as exc:
                row.update(ok=False, error=repr(exc)[:500])
            print(i, row["ok"], row.get("error", ""), flush=True)
            data["rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            args.output.write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")

"""Disjoint exterior and bore treatments in both orders on the same plate cap."""
import argparse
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

from probe_bore_finish import probe
from probe_drilled_edges import closed, CHAIN_EDITS, mass_errors
from probe_plate_finishes import cases, describe, header, measure, volume
from validate_bore_arrays import analytical, valid

NAMES = ("hole", "outside", "inside", "yaw", "shift")
MIX = (.35, -.45, .6, -.7, .4)
GAPS = (.1, .001, 1e-5, 0., -.01)


def specs(reserved=False):
    draw = random.Random(913007).uniform
    for i, s in enumerate(cases()):
        if reserved:
            x, y, r, corner = draw(6., 14.), draw(5., 10.), draw(1.25, 2.), draw(1.3, 2.2)
            q = [r, draw(.2, .9), draw(.2, .95), draw(10., 55.), draw(-8., 8.)]
            yield dict(s, xy=[x, y], z=0. if i % 2 else 10., corner=corner, q=q)
        else:
            for z in (10., 0.):
                yield dict(s, xy=[8., 7.], z=z, corner=1.5, q=[2., .5, .375, 0., 0.])


def plan(s, second_pick=None):
    m = dc.Model()
    r, outside, inside, yaw, shift = [m.param(k, v) for k, v in zip(NAMES, s["q"], strict=True)]
    plate = m.cube(20., 15., 10.)
    if s["rounded"]:
        plate = plate.fillet_edges(s["corner"], direction=(0., 0., 1.))
    x, y = s["xy"]
    part = plate-m.cylinder(r, 12.).translate(x, y, -1.)
    for rim in (s["rim_first"], not s["rim_first"]):
        kind, size, xy = (s["rim"], inside, (x+s["q"][0], y)) if rim else (s["outer"], outside, (10., 0.))
        if second_pick is not None and rim != s["rim_first"]:
            xy = second_pick
        finish = part.fillet_edges if kind == "fillet" else part.chamfer_edges
        part = finish(size, near=(*xy, s["z"]))
    return m.compile(part.rotate(0., 0., yaw).translate(shift, 0., 0.))


def target(s, q):
    r, outside, c, yaw, shift = q
    ext = dict(chain=s["rounded"], style=s["outer"], side=0)
    v, rates = closed(ext, [r, *([s["corner"]] if s["rounded"] else []), outside, yaw, shift])
    a, b = (.5, 1./3.) if s["rim"] == "chamfer" else (1.-math.pi/4., 5./3.-math.pi/2.)
    loss = math.pi*c*c*(2.*r*a+b*c)
    return v-loss, [rates[0]-2.*math.pi*a*c*c, rates[-3], -math.pi*c*(4.*r*a+3.*b*c), 0., 0.]


def reference(s, q):
    r, outside, inside, yaw, shift = q
    z = s["z"]
    stock = cq.Workplane("XY").box(20., 15., 10., centered=False)
    if s["rounded"]:
        stock = stock.edges("|Z").fillet(s["corner"])
    body = stock.val().cut(cq.Solid.makeCylinder(r, 12., (*s["xy"], -1.)))
    for rim in (s["rim_first"], not s["rim_first"]):
        xy, curve = (s["xy"], "CIRCLE") if rim else ((10., 0.), "LINE")
        edge, = [e for e in body.Edges() if e.geomType() == curve and math.dist(e.Center().toTuple(), (*xy, z)) < 1e-7]
        size, style = (inside, s["rim"]) if rim else (outside, s["outer"])
        body = body.fillet(size, [edge]) if style == "fillet" else body.chamfer(size, None, [edge])
    return body.rotate((0., 0., 0.), (0., 0., 1.), yaw).translate((shift, 0., 0.))


def motion(row, p, *, target=target, reference=reference, names=NAMES, mix=MIX, steps=(1e-5, 5e-6)):
    s = row["spec"]
    t = p.initial_theta(dtype=torch.float64)
    expected, rates = target(s, t.tolist())
    m = p.plate_moments(t, circle_segments=48)
    grad, = torch.autograd.grad(m@t.new_tensor([1., .04, -.03, .05]), t)
    row["contraction"] = grad.tolist()

    def endpoint(e, x, h):
        e["native"] = h.plate_moments()
        e["reference"] = describe(reference(s, x.tolist()), target(s, x.tolist())[0])

    probe(row, p, t, expected, rates, names, mix, endpoint=endpoint, steps=steps)
    for test in row["probes"]:
        d = t.new_tensor(mix) if test["name"] == "mixed" else torch.eye(len(t), dtype=t.dtype)[names.index(test["name"])]
        test["slope"] = float(grad@d)/1000.
        if all("reference" in e for e in test["ends"]):
            test["mass_errors"] = list(mass_errors(test))
    row["ok"] = row["ok"] and all("mass_errors" in x and max(x["mass_errors"]) < 1e-6 for x in row["probes"])


def profile(shape, s, q, expected):
    info = describe(shape, expected)
    r, outside, inside, yaw, shift = q
    z = s["z"]
    local = shape.translate((-shift, 0., 0.)).rotate((0., 0., 0.), (0., 0., 1.), -yaw)
    errors = []
    # The wall, shoulder and expanded lip must all be true circles.
    for h, radius in ((10.-z, r), (abs(z-inside), r), (z, r+inside)):
        length = sum(e.Length() for e in local.Edges() if e.geomType() == "CIRCLE" and
                     abs(e.radius()-radius) < 1e-7 and math.dist(e.arcCenter().toTuple(), (*s["xy"], h)) < 1e-7)
        errors.append(abs(length-math.tau*radius))
    extent = 20.-(2.*s["corner"] if s["rounded"] else 0.)
    for pt in ((10., outside, z), (10., 0., abs(z-outside))):
        errors.append(min(math.dist(e.Center().toTuple(), pt)+abs(e.Length()-extent)
                          for e in local.Edges() if e.geomType() == "LINE"))
    info.update(profile=max(errors), areas=sorted((f.geomType(), f.Area()) for f in local.Faces()))
    return info


def edit(row, p, factors, path, *, target=target, reference=reference, profile=profile):
    s = row["spec"]
    t = (p.initial_theta(dtype=torch.float64).detach()*torch.tensor([*factors, 1., 1.], dtype=torch.float64)).requires_grad_()
    q = t.tolist()
    expected, rates = target(s, q)
    rec = dict(q=q, expected=expected, slopes=rates, reference=profile(reference(s, q), s, q, expected))
    row["edits"].append(rec)
    start = perf_counter()
    v, f, n, a, _, meta = p.forward_with_normals(t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    rec["ms"] = (perf_counter()-start)*1000
    h = meta.handle
    mass = p.plate_moments(t, circle_segments=48, pre_captured=h)
    rec.update(mesh=measure(v.detach(), f, n.detach(), a), seeds=h.analytical_seeding_stats(),
               mesh_rates=torch.autograd.grad(volume(v, f), t)[0].tolist(),
               mass=mass.tolist(), rates=torch.autograd.grad(mass[0], t)[0].tolist())
    for label in ("direct", "captured"):
        if label == "direct":
            p.export_step(t, path)
        else:
            path.write_bytes(h.export_step_bytes())
        rec[label] = profile(cq.importers.importStep(str(path)).val(), s, q, expected)


def good(rec):
    v, *moments = rec["mass"]
    ref = rec["reference"]
    for label in ("reference", "direct", "captured"):
        e = rec[label]
        if not (e["valid"] and e["solids"] == 1 and e["kinds"] == ref["kinds"] and e["profile"] < 1e-7
                and math.dist(e["centroid"], ref["centroid"]) < 1e-5 and e["error"] < 1e-6
                and math.dist(e["centroid"], [m/v for m in moments]) < 1e-7 and abs(v/e["volume"]-1.) < 1e-8
                and all(a == b and abs(x-y) < 1e-6 for (a, x), (b, y) in zip(e["areas"], ref["areas"], strict=True))):
            return False
    return (valid(rec["mesh"]) and analytical(rec["seeds"]) and abs(rec["mesh"]["signed_mm3"]/rec["expected"]-1.) < .01
            and all(abs(a/b-1.) < .01 if b else abs(a) < 1e-7 for a, b in zip(rec["mesh_rates"], rec["slopes"], strict=True))
            and all(abs(a-b)/max(1., abs(b)) < 1e-6 for a, b in zip(rec["rates"], rec["slopes"], strict=True)))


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
                    for factors in CHAIN_EDITS if args.mode == "geometry" else CHAIN_EDITS[:1]:
                        edit(row, p, factors, Path(tmp)/"plate.step")
                    row["ok"] = all(map(good, row["edits"]))
            except Exception as exc:
                row.update(error=repr(exc)[:450], ok=False)
            print(i, row["ok"], row.get("error", ""), flush=True)
            data["rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            tmpfile = args.output.with_suffix(".tmp")
            tmpfile.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
            tmpfile.replace(args.output)

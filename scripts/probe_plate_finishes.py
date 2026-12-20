"""Can a drilled plate keep independent inner and outer edge finishes?"""
import argparse
from itertools import product
import json
import math
from pathlib import Path
import tempfile

import cadquery as cq
import torch

import solidgrad as dc
from probe_bore_rims import describe, header, measure, volume
from probe_drilled_edges import closed


def cases():
    for rounded, rim_first, outer, rim in product((False, True), (False, True),
                                                 ("chamfer", "fillet"), ("chamfer", "fillet")):
        yield dict(rounded=rounded, rim_first=rim_first, outer=outer, rim=rim)


def target(s):
    stock, _ = closed(dict(chain=s["rounded"], side=0, style=s["outer"]),
                      [2., *([1.5] if s["rounded"] else []), .5, 0., 0.])
    a, b = (.5, 1./3.) if s["rim"] == "chamfer" else (1.-math.pi/4., 5./3.-math.pi/2.)
    return stock-math.pi*(4.*a*.375**2+b*.375**3)


def build(s):
    m = dc.Model()
    hole = m.param("hole", 2.)
    width = m.param("outside", .5)
    size = m.param("inside", .375)
    p = m.cube(20., 15., 10.)
    part = cq.Workplane("XY").box(20., 15., 10., centered=False)
    if s["rounded"]:
        p = p.fillet_edges(1.5, direction=(0., 0., 1.))
        part = part.edges("|Z").fillet(1.5)
    p = p-m.cylinder(hole, 12.).translate(8., 7., -1.)
    body = part.val().cut(cq.Solid.makeCylinder(2., 12., (8., 7., -1.)))
    for rim in (s["rim_first"], not s["rim_first"]):
        if rim:
            edge, = [e for e in body.Edges() if e.geomType() == "CIRCLE"
                     and math.dist(e.Center().toTuple(), (8., 7., 10.)) < 1e-7]
            style, c, value, near = s["rim"], size, .375, (10., 7., 10.)
        else:
            edge, = [e for e in body.Edges() if e.geomType() == "LINE"
                     and math.dist(e.Center().toTuple(), (10., 0., 10.)) < 1e-7]
            style, c, value, near = s["outer"], width, .5, (10., 0., 10.)
        if style == "fillet":
            p = p.fillet_edges(c, near=near)
            body = body.fillet(value, [edge])
        else:
            p = p.chamfer_edges(c, near=near)
            body = body.chamfer(value, None, [edge])
    return m.compile(p), body


def run(s, path):
    p, body = build(s)
    x = p.initial_theta(dtype=torch.float64)
    expected = target(s)
    row = dict(spec=s, target=expected, occt=describe(body, expected))
    try:
        p.export_step(x, path)
    except dc.SolidGradError as exc:
        row["direct"] = dict(error=str(exc)[:400])
    else:
        row["direct"] = describe(cq.importers.importStep(str(path)).val(), expected)
    try:
        v, f, n, a, _, meta = p.forward_with_normals(x, circle_segments=48, mesh_dtype=x.dtype, retain_handle=True)
        h = meta.handle
        row["mesh"] = measure(v.detach(), f, n.detach(), a)
        path.write_bytes(h.export_step_bytes())
        row["captured"] = describe(cq.importers.importStep(str(path)).val(), expected)
        row["seeds"] = h.analytical_seeding_stats()
        row["rates"] = torch.autograd.grad(volume(v, f), x)[0].tolist()
        mass = p.plate_moments(x, circle_segments=48, pre_captured=h)
        row["mass"] = mass.tolist()
        row["slopes"] = torch.autograd.grad(mass[0], x)[0].tolist()
    except dc.SolidGradError as exc:
        row["error"] = str(exc)[:400]
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    with tempfile.TemporaryDirectory() as work:
        for spec in cases():
            rec = run(spec, Path(work)/"plate.step")
            print(spec, rec["occt"]["error"], rec.get("error", "built"), flush=True)
            data["rows"].append(rec)
    args.output.write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")

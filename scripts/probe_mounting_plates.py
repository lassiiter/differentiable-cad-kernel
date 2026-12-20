"""Count independent rim finishes on regular rows of mounting holes."""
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


def cases():
    for cols, rounded, style in product((2, 3, 4), (False, True), ("chamfer", "fillet")):
        for count in (1, 2, 3, cols*2):
            yield dict(cols=cols, rounded=rounded, style=style, count=count)


def target(s, r, c):
    cols, k = s["cols"], s["count"]
    a, b = (.5, 1./3.) if s["style"] == "chamfer" else (1.-math.pi/4., 5./3.-math.pi/2.)
    area = cols*6.*12.-(1.5**2*(4.-math.pi) if s["rounded"] else 0.)
    v = 10.*(area-2.*cols*math.pi*r*r)-math.pi*k*c*c*(2.*r*a+c*b)
    return v, [-40.*cols*math.pi*r-2.*math.pi*k*c*c*a, -math.pi*k*c*(4.*r*a+3.*c*b)]


def run(row, path):
    s = row["spec"]
    cols = s["cols"]
    centers = [(3.+6.*j, y) for y in (3., 9.) for j in range(cols)]
    m = dc.Model()
    radius = m.param("radius", 1.25)
    size = m.param("size", .35)
    plate = m.cube(6.*cols, 12., 10.)
    ref = cq.Workplane("XY").box(6.*cols, 12., 10., centered=False)
    if s["rounded"]:
        plate = plate.fillet_edges(1.5, direction=(0., 0., 1.))
        ref = ref.edges("|Z").fillet(1.5)
    body = ref.val()
    for x, y in centers:
        plate = plate-m.cylinder(radius, 12.).translate(x, y, -1.)
        body = body.cut(cq.Solid.makeCylinder(1.25, 12., (x, y, -1.)))
    for x, y in centers[:s["count"]]:
        edge, = [e for e in body.Edges() if e.geomType() == "CIRCLE"
                 and math.dist(e.Center().toTuple(), (x, y, 10.)) < 1e-7]
        if s["style"] == "fillet":
            body = body.fillet(.35, [edge])
            plate = plate.fillet_edges(size, near=(x+1.25, y, 10.))
        else:
            body = body.chamfer(.35, None, [edge])
            plate = plate.chamfer_edges(size, near=(x+1.25, y, 10.))
    expected, rates = target(s, 1.25, .35)
    row.update(reference=describe(body, expected), expected=expected, slopes=rates)
    p = m.compile(plate)
    t = p.initial_theta(dtype=torch.float64)
    try:
        p.export_step(t, path)
        row["direct"] = describe(cq.importers.importStep(str(path)).val(), expected)
    except dc.SolidGradError as exc:
        row["direct_error"] = str(exc)
    try:
        v, f, n, a, _, meta = p.forward_with_normals(t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
        h = meta.handle
        row.update(mesh=measure(v.detach(), f, n.detach(), a), seeds=h.analytical_seeding_stats())
        path.write_bytes(h.export_step_bytes())
        row["retained"] = describe(cq.importers.importStep(str(path)).val(), expected)
        row["rates"] = torch.autograd.grad(volume(v, f), t)[0].tolist()
        mass = p.plate_moments(t, pre_captured=h, circle_segments=48)
        row["mass"] = mass.tolist()
        row["grad"] = torch.autograd.grad(mass[0], t)[0].tolist()
    except dc.SolidGradError as exc:
        row["error"] = str(exc)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for s in cases():
            row = dict(spec=s)
            data["rows"].append(row)
            run(row, Path(tmp)/"plate.step")
            print(s, row["reference"]["valid"], row.get("error", "built"), flush=True)
            args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")

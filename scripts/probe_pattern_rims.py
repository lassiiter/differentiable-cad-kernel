"""Can one finish be applied to any of three independently cut through bores?"""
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

CENTERS = ((5., 5.), (15., 5.), (10., 10.))
RADII = (1.5, 1.25, 1.)


def cases():
    for rounded, pick, style in product((False, True), range(3), ("chamfer", "fillet")):
        yield dict(rounded=rounded, pick=pick, style=style)


def run(row, path):
    s = row["spec"]
    m = dc.Model()
    plate = m.cube(20., 15., 10.)
    part = cq.Workplane("XY").box(20., 15., 10., centered=False)
    expected = 3000.-10.*math.pi*sum(r*r for r in RADII)
    if s["rounded"]:
        plate = plate.fillet_edges(1.5, direction=(0., 0., 1.))
        part = part.edges("|Z").fillet(1.5)
        expected -= 10.*(4.-math.pi)*1.5**2
    ref = part.val()
    for i, ((x, y), r) in enumerate(zip(CENTERS, RADII, strict=True)):
        plate = plate-m.cylinder(m.param(f"r{i}", r), 12.).translate(x, y, -1.)
        ref = ref.cut(cq.Solid.makeCylinder(r, 12., (x, y, -1.)))
    j = s["pick"]
    x, y = CENTERS[j]
    edge, = [e for e in ref.Edges() if e.geomType() == "CIRCLE"
             and math.dist(e.Center().toTuple(), (x, y, 10.)) < 1e-7]
    c = .35
    if s["style"] == "fillet":
        ref = ref.fillet(c, [edge])
        finish = plate.fillet_edges
        a, b = 1.-math.pi/4., 5./3.-math.pi/2.
    else:
        ref = ref.chamfer(c, None, [edge])
        finish = plate.chamfer_edges
        a, b = .5, 1./3.
    expected -= math.pi*c*c*(2.*RADII[j]*a+b*c)
    row.update(expected=expected, reference=describe(ref, expected))
    p = m.compile(finish(m.param("size", c), near=(x+RADII[j], y, 10.)))
    t = p.initial_theta(dtype=torch.float64)
    try:
        p.export_step(t, path)
        row["direct"] = describe(cq.importers.importStep(str(path)).val(), expected)
    except dc.SolidGradError as exc:
        row["direct_error"] = str(exc)
    try:
        v, f, n, provenance, _, meta = p.forward_with_normals(
            t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
        h = meta.handle
        row.update(mesh=measure(v.detach(), f, n.detach(), provenance), seeds=h.analytical_seeding_stats())
        path.write_bytes(h.export_step_bytes())
        row["captured"] = describe(cq.importers.importStep(str(path)).val(), expected)
        row["rates"] = torch.autograd.grad(volume(v, f), t)[0].tolist()
        row["mass"] = h.plate_moments()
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
            run(row, Path(tmp)/"pattern.step")
            print(s, row["reference"]["valid"], row.get("error", "built"), flush=True)
    args.output.write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")

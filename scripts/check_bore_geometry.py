"""STEP, independent OCCT construction and mesh volume of edits to drilled plates."""

import argparse
import json
import math
from pathlib import Path
import tempfile

import cadquery as cq
import torch

from probe_bore_rims import cases, describe, displaced, header, model, reference, volume
from validate_bore_arrays import analytical, measure, valid

EDITS = ((1., 1.), (.98, 1.), (1.02, 1.), (1., .98), (1., 1.02))


def geometry(shape, target, spec):
    r, c = spec["radius"], spec["size"]
    x, y = spec.get("center", (8., 7.))
    cap = spec.get("cap", 10.)
    sign = 1. if cap else -1.
    z = cap - sign*c
    kind = "CONE" if spec["treatment"] == "chamfer" else "TORUS"
    band, = [f for f in shape.Faces() if f.geomType() == kind
             and math.dist((f._geomAdaptor().Apex() if kind == "CONE" else
                            f._geomAdaptor().Location()).Coord()[:2], (x, y)) < 1e-7]
    wall, = [f for f in shape.Faces() if f.geomType() == "CYLINDER"
             and math.dist(f._geomAdaptor().Location().Coord()[:2], (x, y)) < 1e-7]
    g = band._geomAdaptor()
    w = wall._geomAdaptor()
    errs = [abs(w.Radius()-r), abs(abs(w.Axis().Direction().Z())-1.),
            abs(abs(g.Axis().Direction().Z())-1.)]
    if kind == "CONE":
        errs.extend([abs(abs(g.SemiAngle())-math.pi/4),
                     math.dist(g.Apex().Coord(), (x, y, z-sign*r))])
    else:
        # The inner equator is tangent to the cylinder. The axial
        # extremum on the circle of major radius is tangent to the cap.
        errs.extend([abs(g.MajorRadius()-r-c), abs(g.MinorRadius()-c),
                     math.dist(g.Location().Coord(), (x, y, z))])
    for face, targets in [(wall, [(r, spec.get("height", 10.)-cap), (r, z)]), (band, [(r, z), (r+c, cap)])]:
        circles = [e for e in face.Edges() if e.geomType() == "CIRCLE"]
        for radius, height in targets:
            arcs = [e for e in circles if abs(e.radius()-radius) < 1e-7
                    and abs(e.startPoint().z-height) < 1e-7 and abs(e.endPoint().z-height) < 1e-7]
            errs.append(abs(sum(e.Length() for e in arcs) - math.tau*radius))
    return dict(**describe(shape, target), profile_error=max(errs))


def edit(program, spec, factors, path):
    r = spec.get("radius", 2.)*factors[0]
    c = spec["size"]*factors[1]
    spec = dict(spec, radius=r, size=c)
    shape, target, slope = reference(spec)
    ref = geometry(shape, target, spec)
    t = torch.tensor([r, c], dtype=torch.float64, requires_grad=True)
    v, f, n, a, _, meta = program.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    h = meta.handle
    grad, = torch.autograd.grad(volume(v, f), t)
    alpha = 1. if spec["treatment"] == "chamfer" else 2. - math.pi/2.
    expected = [-math.pi*(20*r + alpha*c*c), slope]
    row = dict(factors=factors, params=t.tolist(), target=target, reference=ref,
               seeding=h.analytical_seeding_stats(), rates=grad.tolist(), expected=expected,
               mesh=measure(v.detach(), f, n.detach(), a))
    for source in ("direct", "retained"):
        if source == "direct":
            program.export_step(t, path)
        else:
            path.write_bytes(h.export_step_bytes())
        row[source] = geometry(cq.importers.importStep(str(path)).val(), target, spec)
    return row


def passed(row):
    ref = row["reference"]
    for r in (ref, row["direct"], row["retained"]):
        if not (r["valid"] and r["solids"] == 1 and r["kinds"] == ref["kinds"]
                and r["error"] < 1e-6 and r["profile_error"] < 1e-7
                and math.dist(r["centroid"], ref["centroid"]) < 1e-5):
            return False
    return (valid(row["mesh"]) and analytical(row["seeding"])
            and abs(row["mesh"]["signed_mm3"]/row["target"]-1.) < .01
            and all(abs(a/b-1.) < .01 for a, b in zip(row["rates"], row["expected"], strict=True)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--seed", type=int)
    args = parser.parse_args()
    specs = cases() if args.seed is None else displaced(args.seed)
    data = dict(**header(), cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for i, spec in enumerate(specs):
            if spec["treatment"] == "plain":
                continue
            p = model(spec)
            row = dict(spec=spec, edits=[])
            data["rows"].append(row)
            for factors in EDITS:
                try:
                    result = edit(p, spec, factors, Path(tmp)/"part.step")
                    result["ok"] = passed(result)
                except Exception as exc:
                    result = dict(factors=factors, ok=False, exception=repr(exc)[:400])
                row["edits"].append(result)
                args.output.write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")
            print(i, sum(r["ok"] for r in row["edits"]), flush=True)

"""Parallel cutter approaching the actual rounded quarter or a straight wall."""
import argparse
from itertools import product
import json
import math
from pathlib import Path
import tempfile

import cadquery as cq
import torch
import solidgrad as dc
from probe_bore_rims import describe, header, measure


def cases():
    for arc, gap in product((False, True), (.1, .001, 1e-5, 0., -1e-5, -.001, -.01, -.1, -.25)):
        d = 3.-(2.-gap)/math.sqrt(2.)
        yield dict(arc=arc, gap=gap, xy=[d, d] if arc else [1.+gap, 6.])


def chords():
    """Vary distance to the straight chord while the bore stays inside the true arc."""
    for angle, clearance in product((30., 45., 60.), (-.5, -.01, -.001, -1e-5, 0., 1e-5, .001, .01, .5)):
        a = math.radians(angle)
        d = (3./math.sqrt(2.)-1.-clearance)/math.cos(a-math.pi/4.)
        yield dict(arc=True, gap=2.-d, angle=angle, chord=clearance,
                   xy=[3.-d*math.cos(a), 3.-d*math.sin(a)])


def sample(row, path):
    s = row["spec"]
    x, y = s["xy"]
    body = cq.Workplane("XY").box(12., 12., 10., centered=False).edges("|Z").fillet(3.).val()
    ref = body.cut(cq.Solid.makeCylinder(1., 12., (x, y, -1.)))
    row["reference"] = describe(ref, 10.*(144.-9.*(4.-math.pi)-math.pi))
    m = dc.Model()
    stock = m.cube(12., 12., 10.).fillet_edges(3., direction=(0., 0., 1.))
    p = m.compile(stock-m.cylinder(m.param("r", 1.), 12.).translate(x, y, -1.))
    t = p.initial_theta(dtype=torch.float64)
    try:
        p.export_step(t, path)
        row["direct"] = describe(cq.importers.importStep(str(path)).val(), row["reference"]["volume"])
    except Exception as exc:
        row["direct_error"] = repr(exc)[:350]
    try:
        v, f, n, a, _, meta = p.forward_with_normals(t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
        row["mesh"] = measure(v.detach(), f, n.detach(), a)
        row["mass"] = meta.handle.plate_moments()
    except dc.SolidGradError as exc:
        row["error"] = repr(exc)[:350]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--chords", action="store_true")
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for s in chords() if args.chords else cases():
            row = dict(spec=s)
            data["rows"].append(row)
            sample(row, Path(tmp)/"cut.step")
            print(s["arc"], s["gap"], row.get("direct", {}).get("valid"),
                  row.get("direct", {}).get("error"), row.get("mesh", {}).get("closed"),
                  row.get("error", "ok")[:95], flush=True)
            args.output.write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")

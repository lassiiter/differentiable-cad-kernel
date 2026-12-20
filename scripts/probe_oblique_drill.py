"""Check full-span inclined through-drills on round stock against an affine section integral."""

import argparse
from collections import Counter
from itertools import product
import json
import math
from pathlib import Path
import tempfile

import cadquery as cq
import torch

import solidgrad as dc
from check_cross_drill import smooth_volume
from probe_cross_drill import header, measure
from probe_cross_drill_motion import analytical, measure as quality, slope, valid, volume
from validate_cross_drill import imported


def cases():
    for tilt, offset, sign in product((0., -30., -5., 5., 30.), (0., .35, -2.5), (1, -1)):
        yield dict(tilt=tilt, offset=offset, sign=sign)


def run(path, tilt, offset, sign):
    # Let w be the in-plane coordinate normal to the tool axis.
    # w = (z-8) cos(tilt) - x sin(tilt). The Jacobian from dx dy dw
    # to volume is sec(tilt). Within these bounds neither cap clips
    # the intersection and the drill ends always clear the stock.
    angle = math.radians(tilt)
    c, s = math.cos(angle), math.sin(angle)
    assert (5*abs(s)+1.5)/c < 8 and (5+1.5*abs(s))/c < 10
    stock = 400*math.pi
    expected = stock-(stock-smooth_volume(offset, 1.5))/c
    dv = slope(offset, 1.5)/c
    direction = (sign*c, 0., sign*s)
    start = (-10*sign*c, offset, 8-10*sign*s)
    row = dict(tilt=tilt, offset=offset, sign=sign, expected=expected, slope=dv)
    try:
        bar = cq.Solid.makeCylinder(5., 16.)
        tool = cq.Solid.makeCylinder(1.5, 20., start, direction)
        row["occt"] = measure(bar.cut(tool), expected)
    except Exception as exc:
        row["occt"] = dict(error=repr(exc)[:500])
    model = dc.Model()
    r = model.param("drill", 1.5)
    bar = model.cylinder(5., 16., segments=48)
    tool = model.cylinder(r, 20., segments=48).rotate(0., sign*90.-tilt, 0.).translate(*start)
    p = model.compile(bar-tool)
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    try:
        p.export_step(t.detach(), path)
    except Exception as exc:
        row["step"] = dict(error=repr(exc)[:500])
    else:
        try:
            row["step"] = imported(path.read_bytes(), path, expected, offset, 1.5, tilt=tilt)
        except Exception as exc:
            row["step"] = dict(import_error=repr(exc)[:500])
    for n in (24, 48):
        record = row[str(n)] = {}
        try:
            v, f, normals, a, _, meta = p.forward_with_normals(
                t, circle_segments=n, height_segments=1, mesh_dtype=t.dtype, retain_handle=True)
            mesh = quality(v.detach(), f, normals.detach(), a)
            record.update(mesh=mesh, oriented=valid(mesh), error_rel=abs(mesh["signed_mm3"]/expected-1.),
                          seeding=meta.handle.analytical_seeding_stats())
            try:
                data = meta.handle.export_step_bytes()
                record["step"] = imported(data, path, expected, offset, 1.5, tilt=tilt)
            except Exception as exc:
                record["step"] = dict(error=repr(exc)[:500])
            grad, = torch.autograd.grad(volume(v, f), t)
            record.update(analytic=analytical(record["seeding"]), rate=float(grad),
                          slope_error=abs(float(grad)/dv-1.))
        except Exception as exc:
            record["error"] = repr(exc)[:500]
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as work:
        for conf in cases():
            row = run(Path(work)/"oblique.step", **conf)
            data["rows"].append(row)
            tmp = args.output.with_suffix(".tmp")
            tmp.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
            tmp.replace(args.output)
    for label in ("occt", "step", "24", "48"):
        print(label, Counter("error" if "error" in r[label] else
                             "valid solid" if r[label].get("valid") else
                             "oriented" if r[label].get("oriented") else "other"
                             for r in data["rows"]))

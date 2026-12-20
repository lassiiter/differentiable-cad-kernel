"""Check radial and inclined blind drill floors fully inside a round bar."""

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
from probe_cross_drill import header, measure
from probe_cross_drill_motion import analytical, measure as quality, valid, volume
from validate_oblique_motion import integral


def cases(near=False):
    angles = (-5e-6, 5e-6, -1e-6, 1e-6) if near else (0., -30., 30.)
    for tilt, y, sign, floor in product(angles, (0., .35), (1, -1), (-1., 0., 1.)):
        yield dict(tilt=tilt, y=y, sign=sign, floor=floor)


def target(tilt, y, floor, r=1.5):
    # The entire terminal disk lies within the bar. At t=0 the
    # symmetry (x,w) -> (-x,-w) halves every lateral section.
    c, s = math.cos(math.radians(tilt)), abs(math.sin(math.radians(tilt)))
    assert math.hypot(abs(floor)*c+r*s, abs(y)+r) < 5.
    assert (5*s+r)/c < 8. and (5+r*s)/c < 10.
    full = integral(5., r, y, tilt)
    return dict(volume=(400*math.pi+full["volume"])*.5-math.pi*r*r*floor,
                radius=.5*full["radius"]-2*math.pi*r*floor, floor=-math.pi*r*r,
                tilt=.5*full["tilt"])


def build(tilt, y, sign, floor):
    m = dc.Model()
    r = m.param("radius", 1.5)
    depth = m.param("floor", floor)
    angle = m.param("tilt", tilt)
    bar = m.cylinder(5., 16., segments=48)
    tool = m.cylinder(r, 10.+depth, segments=48).translate(0., 0., -10.)
    tool = tool.rotate(0., sign*90.-angle, 0.).translate(0., y, 8.)
    return m.compile(bar-tool)


def run(row, path):
    tilt, y, sign, floor = (row[k] for k in ("tilt", "y", "sign", "floor"))
    ref = row["target"] = target(tilt, y, floor)
    c, s = math.cos(math.radians(tilt)), math.sin(math.radians(tilt))
    try:
        bar = cq.Solid.makeCylinder(5., 16.)
        cutter = cq.Solid.makeCylinder(1.5, 10.+floor, (-10.*sign*c, y, 8.-10.*sign*s), (sign*c, 0., sign*s))
        row["occt"] = measure(bar.cut(cutter), ref["volume"])
    except Exception as exc:
        row["occt"] = dict(error=repr(exc)[:300])
    p = build(tilt, y, sign, floor)
    t = p.initial_theta(dtype=torch.float64)
    for label in ("direct", "24", "48"):
        result = row[label] = {}
        try:
            if label == "direct":
                p.export_step(t, path)
            else:
                v, f, m, a, _, meta = p.forward_with_normals(
                    t, circle_segments=int(label), height_segments=1, mesh_dtype=t.dtype, retain_handle=True)
                mesh = quality(v.detach(), f, m.detach(), a)
                result.update(mesh=mesh, valid_mesh=valid(mesh), seeding=meta.handle.analytical_seeding_stats())
                result["analytic"] = analytical(result["seeding"])
                grad, = torch.autograd.grad(volume(v, f), t)
                result["rates"] = dict(zip(("radius", "floor", "tilt"), grad.tolist(), strict=True))
                path.write_bytes(meta.handle.export_step_bytes())
            shape, = cq.importers.importStep(str(path)).vals()
            result["step"] = measure(shape, ref["volume"])
        except dc.SolidGradError as exc:
            result["refusal"] = str(exc)[:300]
        except Exception as exc:
            result["error"] = repr(exc)[:300]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--near", action="store_true", help="probe both signed tilt stencils near zero")
    args = parser.parse_args()
    data = dict(**header(), cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as work:
        for row in cases(args.near):
            run(row, Path(work)/"blind.step")
            data["rows"].append(row)
            args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
    for label in ("direct", "24", "48"):
        print(label, Counter((r["tilt"], r[label].get("valid_mesh"), r[label].get("step", {}).get("ok"))
                             for r in data["rows"]))

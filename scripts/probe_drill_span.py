"""Check finite inclined tools near the actual stock and drill support limits."""

import argparse
from collections import Counter
from itertools import product
import json
import math
from pathlib import Path
import tempfile

import cadquery as cq
from scipy.optimize import minimize_scalar

import solidgrad as dc
from check_cross_drill import smooth_volume
from probe_cross_drill import header, measure
from validate_cross_drill import branches, topology


def limits(y, angle):
    # At fixed lateral u the overlap is a rectangle in (x,w)
    # with half-widths X,W. Each axial reach is the maximum of
    # a positive linear combination of those two concave functions.
    c = math.cos(math.radians(angle))
    mu = abs(math.sin(math.radians(angle)))

    def reach(a, b):
        def loss(u):
            x = math.sqrt(25.-u*u)
            w = math.sqrt(2.25-(u-y)**2)
            return -(a*x+b*w)/c
        result = minimize_scalar(loss, method="bounded", bounds=(y-1.5, y+1.5),
                                 options=dict(xatol=1e-12))
        assert result.success
        return -result.fun

    return reach(mu, 1.), reach(1., mu)


def cases():
    for y, angle, sign in product((-2.5, 2.5), (-30., 30.), (1, -1)):
        dz, dt = limits(y, angle)
        for name, stock, tool in [
            ("long", 8., 10.),
            ("stock", dz+.05, 10.),
            ("tool", 8., dt+.05),
            ("clip_stock", dz-.05, 10.),
            ("clip_tool", 8., dt-.05),
        ]:
            yield dict(name=name, y=y, tilt=angle, sign=sign, z=stock if y > 0 else 16.-stock,
                       half=tool, extent_z=dz, extent_tool=dt)


def run(row, path):
    y, angle, sign, z, half = (row[k] for k in ("y", "tilt", "sign", "z", "half"))
    c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
    start = (-sign*half*c, y, z-sign*half*s)
    expected = 400*math.pi-(400*math.pi-smooth_volume(y, 1.5))/c
    row["through_volume"] = expected
    try:
        cutter = cq.Solid.makeCylinder(1.5, 2*half, start, (sign*c, 0., sign*s))
        shape = cq.Solid.makeCylinder(5., 16.).cut(cutter)
        row["occt"] = measure(shape, expected)
    except Exception as exc:
        row["occt"] = dict(error=repr(exc)[:300])

    model = dc.Model()
    radius = model.param("drill", 1.5)
    bar = model.cylinder(5., 16., segments=48)
    tool = model.cylinder(radius, 2*half, segments=48)
    tool = tool.rotate(0., sign*90.-angle, 0.).translate(*start)
    program = model.compile(bar-tool)
    for key in ("direct", "capture"):
        sample = row[key] = {}
        try:
            if key == "direct":
                program.export_step([1.5], path)
            else:
                capture = program.capture([1.5], circle_segments=48, height_segments=1)
                sample.update(analytic=capture.all_analytic(), mesh_volume=capture.volume)
                path.write_bytes(capture.export_step_bytes())
            shape, = cq.importers.importStep(str(path)).vals()
            sample.update(measure(shape, expected))
            sample.update(shared=topology(path.read_bytes()),
                          rings=branches(shape.translate((0., 0., 8.-z)), y, 1.5, tilt=angle))
        except dc.SolidGradError as exc:
            sample["refusal"] = str(exc)[:500]
        except Exception as exc:
            sample["error"] = repr(exc)[:300]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for row in cases():
            run(row, Path(tmp)/"span.step")
            data["rows"].append(row)
            args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
    for key in ("occt", "direct", "capture"):
        print(key, Counter((r["name"], r[key].get("valid", "refused" if "refusal" in r[key] else "error"))
                           for r in data["rows"]))

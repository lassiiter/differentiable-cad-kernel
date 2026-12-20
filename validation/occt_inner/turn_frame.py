"""Move the profile and revolution axis directly, without any output transforms."""
import json
import sys

import cadquery as cq
import solidgrad
from solidgrad.expr import cos, sin
import numpy as np

from axial_scale import geometry, gradients, OUT
from models import environment, serialize, SCRATCH
from multi_revolve import profiles
from operations import attempt, mesh_check, LIMITS, SEGMENTS, STEPS
from trim_fields import check_model

NAMES = ["radius", "height", "yaw_rad", "tilt_rad", "origin_x"]


def outlines(r, h):
    return dict(**profiles(r, h), cylinder=[(0, 0), (r, 0), (r, h), (0, h)],
                frustum=[(0, 0), (r, 0), (4, h), (0, h)])


def reference(kind, x):
    r, h, yaw, tilt, dx = x
    body = (cq.Workplane("XZ").polyline(outlines(r, h)[kind]).close()
            .revolve(360, (0, 0), (0, 1)).val()
            .rotate((0, 0, 0), (0, 0, 1), np.rad2deg(yaw))
            .rotate((0, 0, 0), (1, 0, 0), np.rad2deg(tilt)).translate((dx, -2., 1.)))
    assert body.isValid() and len(body.Solids()) == 1
    return body


def run(version):
    x = np.array([8., 18., .27, -.42, 3.5])
    rows = []
    doc = dict(environment=environment(), steps=STEPS, limits=LIMITS, names=NAMES,
               segments=SEGMENTS, rows=rows)
    SCRATCH.mkdir(parents=True, exist_ok=True)
    for kind in outlines(*x[:2]):
        m = solidgrad.Model()
        r, h, yaw, tilt, dx = [m.param(k, v) for k, v in zip(NAMES, x)]
        axis = (0., -sin(tilt), cos(tilt))
        x_dir = (cos(yaw), sin(yaw)*cos(tilt), sin(yaw)*sin(tilt))
        origin = (dx, -2., 1.)
        p = m.compile(m.revolve(outlines(r, h)[kind], axis_origin=origin, axis_dir=axis,
                                origin=origin, x_dir=x_dir, y_dir=axis))
        ref = lambda z: reference(kind, z)
        shape = ref(x)
        path = SCRATCH / f"frame{version}_{kind}.step"
        row = dict(kind=kind, x=x)
        row["step"] = attempt(lambda: geometry(p, x, path, shape))
        row["mesh"] = attempt(lambda: mesh_check(p, x, shape))
        row["moments"] = attempt(lambda: gradients(p, x, ref))
        row["fields"] = attempt(lambda: check_model(
            dict(x=x), 64, "roundoff", p, NAMES, steps=(1e-5, 5e-6)))
        bad = [k for k in ("step", "mesh", "moments", "fields") if not row[k]["ok"]]
        row["ok"] = not bad
        rows.append(row)
        print(kind, bad, flush=True)
    (OUT / f"frame{version}.json").write_text(
        json.dumps(doc, indent=2, allow_nan=False, default=serialize)+"\n")
    return all(r["ok"] for r in rows)


if __name__ == "__main__":
    raise SystemExit(int(not run(sys.argv[1])))

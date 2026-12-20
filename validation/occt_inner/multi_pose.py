"""Independent transforms, segments and profile winding on multi-wall revolutions."""
import json
import sys

import cadquery as cq
import solidgrad
import numpy as np

from axial_scale import geometry, gradients, OUT
from models import environment, serialize, SCRATCH
from multi_revolve import profiles
from operations import attempt, mesh_check, LIMITS, SEGMENTS, STEPS
from trim_fields import check_model

NAMES = ["radius", "height", "yaw", "shift", "tilt", "radial", "axial"]
DENSITIES = [31, 64]


def build(kind, reverse, x, m=None):
    r, h, yaw, shift, tilt, s, t = x
    points = profiles(r, h)[kind]
    if reverse:
        points.reverse()
    if m:
        body = (m.revolve(points).scale(s, s, t).rotate(0., 0., yaw)
                .rotate(tilt, 0., 0.).translate(shift, -1., 3.))
        if reverse:
            body = body.mirror((1., 0., 0.), (1., 0., 0.))
        return m.compile(body)
    body = (cq.Workplane("XZ").polyline([(a*s, b*t) for a, b in points]).close()
            .revolve(360, (0, 0), (0, 1)).val().rotate((0, 0, 0), (0, 0, 1), yaw)
            .rotate((0, 0, 0), (1, 0, 0), tilt).translate((shift, -1., 3.)))
    if reverse:
        body = body.mirror("YZ", (1., 0., 0.))
    assert body.isValid() and len(body.Solids()) == 1
    return body


def run(version):
    rows = []
    doc = dict(environment=environment(), steps=STEPS, limits=LIMITS, names=NAMES,
               segments=SEGMENTS, densities=DENSITIES, rows=rows)
    SCRATCH.mkdir(parents=True, exist_ok=True)
    x = np.array([8.5, 16., -37., 4., 28., 1.15, .7])
    for kind in profiles(*x[:2]):
        for reverse in (False, True):
            m = solidgrad.Model()
            p = build(kind, reverse, [m.param(k, v) for k, v in zip(NAMES, x)], m)
            ref = lambda z: build(kind, reverse, z)
            shape = ref(x)
            path = SCRATCH / f"multi_pose{version}_{len(rows)}.step"
            row = dict(kind=kind, reverse=reverse, x=x)
            row["step"] = attempt(lambda: geometry(p, x, path, shape))
            row["mesh"] = attempt(lambda: mesh_check(p, x, shape))
            row["moments"] = attempt(lambda: gradients(p, x, ref))
            for n in DENSITIES:
                row[f"fields{n}"] = attempt(lambda: check_model(
                    dict(x=x), n, "roundoff", p, NAMES, steps=(1e-5, 5e-6)))
            bad = [k for k in ["step", "mesh", "moments", "fields31", "fields64"] if not row[k]["ok"]]
            row["ok"] = not bad
            rows.append(row)
            print(kind, reverse, bad, flush=True)
    (OUT / f"multi_pose{version}.json").write_text(
        json.dumps(doc, indent=2, allow_nan=False, default=serialize)+"\n")
    return all(r["ok"] for r in rows)


if __name__ == "__main__":
    raise SystemExit(int(not run(sys.argv[1])))

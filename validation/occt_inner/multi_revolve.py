"""Test multi-wall full revolutions including annuli and non-planar joins."""
import json
import sys

import cadquery as cq
import solidgrad
import numpy as np

from axial_scale import geometry, gradients, OUT
from models import environment, serialize, SCRATCH
from operations import attempt, mesh_check, LIMITS, SEGMENTS, STEPS
from trim_fields import check_model

NAMES = ["radius", "height", "yaw", "shift"]


def profiles(r, h):
    return dict(
        tube=[(r, 0), (r, h), (4, h), (4, 0)],
        cup=[(0, 0), (r, 0), (r+2, h), (r-1, h), (r-3, 3), (0, 3)],
        step=[(0, 0), (r, 0), (r, 5), (4, 5), (4, h), (0, h)],
        flared=[(0, 0), (r, 0), (r, 5), (4, h), (0, h)],
        waist=[(0, 0), (r, 0), (4, 5), (r, h), (0, h)])


def reference(kind, x):
    r, h, yaw, shift = x
    body = (cq.Workplane("XZ").polyline(profiles(r, h)[kind]).close()
            .revolve(360, (0, 0), (0, 1)).val()
            .rotate((0, 0, 0), (0, 0, 1), yaw).translate((shift, 0, 0)))
    assert body.isValid() and len(body.Solids()) == 1
    return body


def run(version):
    x = np.array([8., 18., 19., 2.])
    rows = []
    doc = dict(environment=environment(), steps=STEPS, limits=LIMITS, names=NAMES,
               segments=SEGMENTS, rows=rows)
    SCRATCH.mkdir(parents=True, exist_ok=True)
    for kind in profiles(*x[:2]):
        m = solidgrad.Model()
        r, h, yaw, shift = [m.param(k, v) for k, v in zip(NAMES, x)]
        p = m.compile(m.revolve(profiles(r, h)[kind]).rotate(0, 0, yaw).translate(shift, 0, 0))
        ref = lambda z: reference(kind, z)
        shape = ref(x)
        path = SCRATCH / f"multi{version}_{kind}.step"
        row = dict(kind=kind, x=x)
        row["step"] = attempt(lambda: geometry(p, x, path, shape))
        row["mesh"] = attempt(lambda: mesh_check(p, x, shape))
        row["moments"] = attempt(lambda: gradients(p, x, ref))
        for n in [64, SEGMENTS]:
            row[f"fields{n}"] = attempt(lambda: check_model(
                dict(x=x), n, "roundoff", p, NAMES, steps=(1e-5, 5e-6)))
        bad = [k for k in ("step", "mesh", "moments", "fields64", "fields128") if not row[k]["ok"]]
        row["ok"] = not bad
        rows.append(row)
        print(kind, bad, flush=True)
    (OUT / f"multi{version}.json").write_text(
        json.dumps(doc, indent=2, allow_nan=False, default=serialize)+"\n")
    return all(r["ok"] for r in rows)


if __name__ == "__main__":
    raise SystemExit(int(not run(sys.argv[1])))

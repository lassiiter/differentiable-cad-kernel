"""Exercise material meridians under tilted rotations and reflections."""
import json
import sys

import cadquery as cq
import solidgrad
import numpy as np

from axial_scale import geometry, gradients, OUT
from models import environment, serialize, SCRATCH
from operations import attempt, mesh_check, LIMITS, SEGMENTS, STEPS
from trim_fields import check_model

NAMES = ["radius", "height", "yaw", "tilt", "orbit", "shift"]
KINDS = ["cylinder", "tip", "frustum", "revolved", "revolved_cylinder", "revolved_tip"]


def build(kind, mirror, x, m=None):
    r, h, yaw, tilt, orbit, shift = x
    if m:
        if kind == "cylinder":
            body = m.cylinder(r, h)
        elif kind in ("tip", "frustum"):
            body = m.cone(r, 0. if kind == "tip" else 3., h)
        else:
            pts = [(0., 0.), (r, 0.)]
            if kind != "revolved_tip":
                pts.append((r if kind == "revolved_cylinder" else 3., h))
            body = m.revolve(pts + [(0., h)])
        body = (body.scale(1.25, 1.25, .8).rotate(0., 0., yaw)
                .rotate(tilt, 0., 0.).translate(shift, 3., -1.)
                .rotate_axis((1., 2., 3.), orbit, origin=(2., 3., 4.)))
        if mirror:
            body = body.mirror((1., 0., 0.), (1., 0., 0.))
        return m.compile(body)

    if kind in ("cylinder", "revolved_cylinder"):
        body = cq.Solid.makeCylinder(1.25*r, .8*h)
    else:
        body = cq.Solid.makeCone(1.25*r, 0. if "tip" in kind else 3.75, .8*h)
    body = (body.rotate((0, 0, 0), (0, 0, 1), yaw).rotate((0, 0, 0), (1, 0, 0), tilt)
            .translate((shift, 3., -1.)).rotate((2, 3, 4), (3, 5, 7), orbit))
    if mirror:
        body = body.mirror("YZ", (1., 0., 0.))
    assert body.isValid() and len(body.Solids()) == 1
    return body


def main(version):
    rows = []
    doc = dict(environment=environment(), steps=STEPS, limits=LIMITS,
               names=NAMES, segments=SEGMENTS, rows=rows)
    SCRATCH.mkdir(parents=True, exist_ok=True)
    for kind in KINDS:
        for mirror in (False, True):
            x = np.array([5., 15., -43., 37., 71., 2.])
            m = solidgrad.Model()
            params = [m.param(k, v) for k, v in zip(NAMES, x)]
            p = build(kind, mirror, params, m)
            ref = lambda z: build(kind, mirror, z)
            shape = ref(x)
            path = SCRATCH / f"tilt{version}_{len(rows)}.step"
            row = dict(kind=kind, mirror=mirror, x=x)
            row["step"] = attempt(lambda: geometry(p, x, path, shape))
            row["mesh"] = attempt(lambda: mesh_check(p, x, shape))
            row["moments"] = attempt(lambda: gradients(p, x, ref))
            row["fields"] = attempt(lambda: check_model(dict(x=x), SEGMENTS, "roundoff", p, NAMES,
                                                         steps=(1e-5, 5e-6)))
            bad = [k for k in ("step", "mesh", "moments", "fields") if not row[k]["ok"]]
            row["ok"] = not bad
            print(kind, mirror, bad, flush=True)
            rows.append(row)
    (OUT / f"tilt{version}.json").write_text(
        json.dumps(doc, indent=2, allow_nan=False, default=serialize)+"\n")
    return all(r["ok"] for r in rows)


if __name__ == "__main__":
    raise SystemExit(int(not main(sys.argv[1])))

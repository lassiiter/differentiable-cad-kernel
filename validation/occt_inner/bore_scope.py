"""Compare shape-equivalent boolean and sketch holes, and screen adjacent families."""
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np

from arc_material import boundary
from models import SCRATCH, environment, serialize
from operations import attempt, mesh_check, step_check
from tolerances import inspect

KINDS = ["sketch", "boolean", "blind", "counterbore", "rectangle"]


def stock(kind, m=None):
    if m is None:
        base = cq.Solid.makeBox(48., 32., 12., (-24., -16., 0.))
        if kind == "rectangle":
            return base.cut(cq.Solid.makeBox(10., 8., 16., (-12., -2., -2.)))
        z = 5. if kind == "blind" else -2.
        body = base.cut(cq.Solid.makeCylinder(4., 16., (-7., 2., z)))
        if kind == "counterbore":
            body = body.cut(cq.Solid.makeCylinder(8., 8., (-7., 2., 7.)))
        return body
    s = m.sketch().rect(-24., -16., 48., 32.)
    if kind == "rectangle":
        return s.rect_hole(-12., -2., 10., 8.).extrude(12.)
    if kind == "sketch":
        return s.circle_hole(-7., 2., 4.).extrude(12.)
    part = s.extrude(12.) - m.cylinder(4., 16.).translate(-7., 2., 5. if kind == "blind" else -2.)
    if kind == "counterbore":
        part = part - m.cylinder(8., 8.).translate(-7., 2., 7.)
    return part


def compare(kind, route, raw, radius):
    ref = cq.Workplane(obj=raw).edges().fillet(radius).val() if route else raw
    assert ref.isValid() and len(ref.Solids()) == len(ref.Shells()) == 1
    m = solidgrad.Model()
    base = stock(kind, m)
    p = m.compile(getattr(base, route)(m.param("r", radius)) if route else base)
    x = np.array([radius] if route else [], dtype=np.float64)
    path = SCRATCH/f"bore_scope_{kind}.step"
    row = dict(reference_volume=ref.Volume(), reference_area=ref.Area(),
               step=attempt(lambda: step_check(p, x, path, ref)),
               mesh=attempt(lambda: mesh_check(p, x, ref)))
    if row["step"].get("valid"):
        out = cq.importers.importStep(str(path)).val()
        a, b = boundary(out, ref), boundary(ref, out)
        tol = inspect(out)
        row["boundary"] = dict(to_ref=a, from_ref=b, imported=tol,
                               ok=max(a["max_mm"], b["max_mm"])<1e-6 and tol["max_mm"]<1e-5)
    row["ok"] = all(row.get(k, {}).get("ok") for k in ("step", "mesh", "boundary"))
    return row


if __name__ == "__main__":
    radius = 1.
    data = dict(environment=environment(), radius=radius, segments=128, cases=[])
    for kind in KINDS:
        raw = stock(kind)
        for route in [None, "fillet", "fillet_edges", "edge_blend"]:
            row = attempt(lambda: compare(kind, route, raw, radius))
            row.update(kind=kind, route=route)
            data["cases"].append(row)
            print(kind, route, row["ok"], row.get("exception", row.get("step", {}).get("exception", "")),
                  flush=True)
            Path(sys.argv[1]).write_text(json.dumps(data, indent=2, default=serialize,
                                                  allow_nan=False)+"\n")
    raise SystemExit(int(not all(q["ok"] for q in data["cases"])))

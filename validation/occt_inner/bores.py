"""Round over the complete rim of a plate, including circular through bores."""
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np

from arc_material import boundary
from models import environment, SCRATCH, serialize
from operations import attempt, mesh_check, step_check
import operations
from tolerances import inspect

CASES = ["plate", "rounded", "pair", "disk", "half"]
X = np.array([12., 1.65, 4., -7., 2.])
KEYS = ["height", "blend", "bore", "cx", "cy"]


def holes(kind, b, x, y):
    return [(x, y, b)] + ([(11., -4., 3.5)] if kind == "pair" else [])


def program(kind, z, rotate_first=False, route="fillet"):
    m = solidgrad.Model()
    h, r, b, x, y = [m.param(key, float(v)) for key, v in zip(KEYS, z)]
    s = m.sketch()
    if kind == "rounded":
        s.rounded_rect(-24, -16, 48, 32, 6)
    elif kind == "disk":
        s.move_to(20, 0).arc_to(-20, 0, center=(0, 0)).arc_to(20, 0, center=(0, 0))
    elif kind == "half":
        s.move_to(3, 20).arc_to(3, -20, center=(3, 0)).line_to(3, 20)
    else:
        s.rect(-24, -16, 48, 32)
    if kind == "boolean":
        part = s.extrude(h) - m.cylinder(b, h+4.).translate(x, y, -2.)
    else:
        for cx, cy, a in holes(kind, b, x, y):
            s.circle_hole(cx, cy, a)
        part = s.extrude(h)
    if not rotate_first:
        part = getattr(part, route)(r)
    if len(z) == 6:
        part = part.rotate_axis((1., -2., 3.), m.param("angle", float(z[5])))
    if rotate_first:
        part = getattr(part, route)(r)
    return m.compile(part)


def reference(kind, z):
    h, r, b, x, y = map(float, z)
    w = cq.Workplane("XY")
    if kind == "disk":
        stock = w.circle(20).extrude(h)
    elif kind == "half":
        stock = w.moveTo(3, 20).threePointArc((-17, 0), (3, -20)).close().extrude(h)
    else:
        stock = w.rect(48, 32).extrude(h)
        if kind == "rounded":
            stock = stock.edges("|Z").fillet(6.)
    for cx, cy, a in holes(kind, b, x, y):
        stock = stock.cut(cq.Solid.makeCylinder(a, h+2, (cx, cy, -1)))
    ref = stock.edges().fillet(r).val()
    assert ref.isValid() and len(ref.Solids()) == len(ref.Shells()) == 1
    return ref


def trial(kind, z, n, p=None):
    if p is None:
        p = program(kind, z)
    ref = reference(kind, z)
    path = SCRATCH / f"filleted_{kind}.step"
    operations.SEGMENTS = n
    row = dict(kind=kind, x=z, occt=[ref.Volume(), ref.Area(), *ref.Center().toTuple()],
               step=attempt(lambda: step_check(p, z, path, ref)),
               mesh=attempt(lambda: mesh_check(p, z, ref)))
    if row["step"].get("valid"):
        out = cq.importers.importStep(str(path)).val()
        d = [boundary(out, ref), boundary(ref, out)]
        tol = inspect(out)
        row["boundary"] = dict(to_ref=d[0], from_ref=d[1], imported=tol,
                               ok=max(q["max_mm"] for q in d)<1e-6 and tol["max_mm"]<1e-5)
    row["ok"] = all(row.get(k, {}).get("ok") for k in ("step", "mesh", "boundary"))
    return row


if __name__ == "__main__":
    output = Path(sys.argv[1])
    n = int(sys.argv[2])
    data = dict(environment=environment(), parameters=KEYS, segments=n, limits=operations.LIMITS,
                metrics=["volume", "area", "cx", "cy", "cz"], cases=[])
    for kind in (sys.argv[3:] or CASES):
        result = attempt(lambda: trial(kind, X, n))
        result.update(kind=kind, x=X)
        print(kind, result["ok"], result.get("exception", ""),
              {k: v.get("exception", v["ok"]) for k, v in result.items()
               if isinstance(v, dict) and "ok" in v}, flush=True)
        data["cases"].append(result)
        output.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(row["ok"] for row in data["cases"])))

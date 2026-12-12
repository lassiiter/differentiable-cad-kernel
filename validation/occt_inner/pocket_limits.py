"""Probe both sides of the circular floor, axial and shoulder limits."""
import json
from pathlib import Path
import sys

import cadquery as cq
import numpy as np

from arc_material import boundary
from models import SCRATCH, environment, serialize
from operations import attempt, mesh_check, step_check
from pocket_grad import program, reference
from tolerances import inspect


def compare(kind, x, gap):
    p = program(kind, x)
    path = SCRATCH/f"limits_{kind}.step"
    try:
        ref = reference(kind, x)
        result = dict(occt=dict(ok=True, volume=ref.Volume(), area=ref.Area()))
    except Exception as exc:
        result = dict(occt=dict(ok=False, exception=repr(exc)))
        # Calls still attempt the kernel build before any geometry comparison.
        ref = reference(kind, x[:-1])
    result.update(step=attempt(lambda: step_check(p, x, path, ref)),
                  mesh=attempt(lambda: mesh_check(p, x, ref)))
    if result["step"].get("valid"):
        out = cq.importers.importStep(str(path)).val()
        a, b = boundary(out, ref), boundary(ref, out)
        tol = inspect(out)
        result.update(boundary=dict(to_ref=a, from_ref=b, imported=tol,
                                    ok=max(a["max_mm"], b["max_mm"])<1e-6 and tol["max_mm"]<1e-5))
    if gap>0:
        result["ok"] = all(result.get(k, {}).get("ok") for k in ("step", "mesh", "boundary", "occt"))
    else:
        result["ok"] = (not result["occt"]["ok"] and all(
            "insufficient clearance" in result[k].get("exception", "") for k in ("step", "mesh")))
    return result


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    data = dict(environment=environment(), segments=128, cases=[])
    for name, kind, base, i, factor in [
        ("floor", "top", [12., 2., 7., -7., 2., 2.], 1, 0.5),
        ("depth", "bottom", [12., 4., 3., -7., 2., 1.5], 2, 1.),
        ("shoulder", "counter", [12., 7., 6., -7., 2., 4., 1.5], 1, 1.),
        ("pilot", "counter", [12., 8., 9., -7., 2., 4., 1.5], 2, -1.),
        ("torus", "top", [12., 4., 7., -7., 2., 2.], 5, 1.),
    ]:
        for delta in [.1, 0., -.1]:
            x = np.array(base)
            x[i] += factor*delta
            gap = 2*(x[1]-x[5]) if name == "torus" else delta
            row = attempt(lambda: compare(kind, x, gap))
            row.update(name=name, kind=kind, x=x, gap=gap)
            data["cases"].append(row)
            print(name, gap, row["ok"], [k for k in ("step", "mesh", "occt", "boundary")
                                          if k in row and not row[k].get("ok")], flush=True)
            dest.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(row["ok"] for row in data["cases"])))

"""Screen simple box blends against OCCT, including size-dependent volume slopes."""

import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path
import subprocess
import tempfile

import cadquery as cq
import numpy as np
import torch

import solidgrad as dc
import solidgrad._solidgrad
from validate_opening_replay import measure, valid

SIZE = (12., 10., 8.)
PARAMETERS = (0.25, 1.25, 3.9)


def analytic(kind, scope, r):
    x, y, z = SIZE
    if scope != "all":
        removed = 1-math.pi/4 if kind == "fillet" else .5
        return x*y*z - (1 if scope == "one" else 4)*z*removed*r*r
    if kind == "fillet":
        a, b, c = (side-2*r for side in SIZE)
        return (a*b*c + 2*r*(a*b+b*c+a*c) + math.pi*r*r*(a+b+c) + 4*math.pi*r**3/3)
    # The all-edge chamfer has multiple possible corner conventions.
    return None


def reference(kind, scope, r):
    box = cq.Workplane("XY").box(*SIZE, centered=(False, False, False))
    selector = {"one": cq.selectors.NearestToPointSelector((0., 0., SIZE[2]/2)),
                "vertical": "|Z", "all": None}[scope]
    edges = box.edges(selector)
    if edges.size() != {"one": 1, "vertical": 4, "all": 12}[scope]:
        raise ValueError("unexpected OCCT edge selection")
    solid = getattr(edges, kind)(r).val()
    if not solid.isValid() or len(solid.Solids()) != 1:
        raise ValueError("invalid reference")
    return solid


def model(kind, scope, r):
    m = dc.Model()
    size = m.param("size", r)
    stock = m.cube(*SIZE)
    if scope == "all":
        part = getattr(stock, kind)(size)
    else:
        query = dict(near=(0., 0., SIZE[2]/2)) if scope == "one" else dict(direction=(0., 0., 1.))
        part = getattr(stock, kind+"_edges")(size, **query)
    return m.compile(part)


def properties(solid):
    return dict(mm3=solid.Volume(1e-9), center_mm=list(solid.Center().toTuple()), faces=len(solid.Faces()),
                valid=solid.isValid() and len(solid.Solids()) == 1)


def capture(p, n, ref, slope):
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, normals, idx, _, meta = p.forward_with_normals(
        t, circle_segments=n, mesh_dtype=t.dtype, retain_handle=True)
    mesh = measure(v.detach(), f, normals.detach(), idx)
    a, b, c = v[f.long()].unbind(1)
    volume = (a*torch.cross(b, c, dim=1)).sum()/6
    grad, = torch.autograd.grad(volume, t)
    result = dict(mesh=mesh, rounded=measure(v.detach().float().double(), f, normals.detach(), idx),
                  seeding=meta.handle.analytical_seeding_stats(), volume_rel=abs(volume.item()/ref["mm3"]-1),
                  derivative_mm2=grad.item(), derivative_rel=abs(grad.item()/slope-1))
    result["ok"] = (valid(mesh) and valid(result["rounded"]) and result["volume_rel"] < .01
                    and result["derivative_rel"] < .01)
    return result


def evaluate(row, path):
    kind, scope, size = row["kind"], row["scope"], row["size_mm"]
    ref = row["occt"] = properties(reference(kind, scope, size))
    ref["slopes_mm2"] = []
    for h in (1e-4, 1e-5):
        a, b = [reference(kind, scope, size+sign*h).Volume(1e-9) for sign in (1, -1)]
        ref["slopes_mm2"].append((a-b)/(2*h))
    slope = ref["slopes_mm2"][-1]
    value = analytic(kind, scope, size)
    if value is not None:
        slope = analytic(kind, scope, size+1e-20j).imag/1e-20
        row["analytic"] = dict(mm3=value, derivative_mm2=slope)
        if abs(value/ref["mm3"]-1) > 1e-8:
            raise ValueError("reference mass mismatch")
    if any(abs(g/slope-1) > 1e-6 for g in ref["slopes_mm2"]):
        raise ValueError("reference derivative mismatch")
    p = model(kind, scope, size)
    try:
        step = p.export_step([size], path)
        q = row["step"] = properties(cq.importers.importStep(str(step)).val())
        q["volume_rel"] = abs(q["mm3"]/ref["mm3"]-1)
        q["center_error_mm"] = float(np.linalg.norm(np.subtract(q["center_mm"], ref["center_mm"])))
        q["ok"] = q["valid"] and q["volume_rel"] < 1e-6 and q["center_error_mm"] < 1e-5
    except Exception as exc:
        row["step"] = dict(ok=False, error=repr(exc)[:480])
    for n in (24, 48):
        try:
            row[str(n)] = capture(p, n, ref, slope)
        except Exception as exc:
            row[str(n)] = dict(ok=False, error=repr(exc)[:480])
    return row["step"]["ok"] and row["48"]["ok"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  cadquery=cq.__version__, dimensions_mm=SIZE, rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for i, (kind, scope, size) in enumerate(itertools.product(
                ("fillet", "chamfer"), ("one", "vertical", "all"), PARAMETERS)):
            row = dict(kind=kind, scope=scope, size_mm=size, ok=False)
            try:
                row["ok"] = evaluate(row, Path(tmp)/f"box-{i}.step")
            except Exception as exc:
                row["error"] = repr(exc)[:480]
            report["rows"].append(row)
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
            print(kind, scope, size, row["ok"], row.get("error", ""), flush=True)
    raise SystemExit(int(not all(row["ok"] for row in report["rows"])))

"""Booleans on hollow stock, compared to independent OCCT and closed forms."""
from math import pi
from pathlib import Path
import json
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from bore_grad import check_model, SCALE, LIMIT
from fixtures import boundary
from models import SCRATCH, environment, serialize
from operations import attempt, mesh_check, step_check

CASES = [f"{stock}_{tool}_{op}" for stock in ("box", "drum")
         for tool in ("slot", "round") for op in ("open", "through", "boss", "plug", "blind")]
PARAM = ["height", "wall", "radius", "x"]


def build(kind, z, native):
    stock, tool, op = kind.split("_")
    if native:
        m = solidgrad.Model()
        h, t, r, x = [m.param(k, float(v)) for k, v in zip(PARAM, z)]
    else:
        h, t, r, x = z

    def box(a, b, height, dx, dy, dz):
        if native:
            return m.cube(a, b, height).translate(dx, dy, dz)
        return cq.Solid.makeBox(a, b, height, (dx, dy, dz))

    def cyl(radius, height, dx, dz):
        if native:
            return m.cylinder(radius, height).translate(dx, 0., dz)
        return cq.Solid.makeCylinder(radius, height, (dx, 0., dz))

    def blank(d):
        if stock == "box":
            return box(32-2*d, 24-2*d, h-2*d, d-16, d-12, d)
        return cyl(16-d, h-2*d, 0., d)

    outer = blank(0.)
    shell = outer.shell(t) if native else outer.cut(blank(t))
    lo = -2. if op == "through" else h-t/2 if op == "blind" else h-t-2.
    height = h+3.-lo
    p = box(2*r, 5., height, x-r, -2.5, lo) if tool == "slot" else cyl(r, height, x, lo)
    if native:
        return m.compile(shell | p if op == "boss" else shell & p if op == "plug" else shell - p)
    result = shell.fuse(p) if op == "boss" else shell.intersect(p) if op == "plug" else shell.cut(p)
    assert result.isValid() and len(result.Solids()) == 1
    return result


def formula(kind, z):
    stock, tool, op = kind.split("_")
    h, t, r, x = z
    def props(d):
        a, b, radius = 32-2*d, 24-2*d, 16-d
        area, length = (a*b, 2*(a+b)) if stock == "box" else (pi*radius**2, 2*pi*radius)
        return area*(h-2*d), 2*area+length*(h-2*d)
    v, s = props(t*0)
    vi, si = props(t)
    v, s = v-vi, s+si
    a, length = (10*r, 4*r+10) if tool == "slot" else (pi*r*r, 2*pi*r)
    if op == "plug":
        return torch.stack([a*t, 2*a+length*t, x, 0*x, h-t/2])
    if op == "boss":
        dv, ds, dz = 5*a, 5*length, (3*(h+1.5)+2*(h-t-1))/5
    elif op == "blind":
        dv, ds, dz = -a*t/2, length*t/2, h-t/4
    else:
        n = 2 if op == "through" else 1
        dv, ds, dz = -n*a*t, n*(length*t-2*a), h/2 if n == 2 else h-t/2
    return torch.stack([v+dv, s+ds, x*dv/(v+dv), 0*x, (h*v/2+dz*dv)/(v+dv)])


def run(kind, x, path):
    ref = lambda z: build(kind, z, False)
    target = ref(x)
    exact = formula(kind, torch.tensor(x)).numpy()
    occt = np.array([target.Volume(), target.Area(), *target.Center().toTuple()])
    assert np.allclose(exact, occt, atol=1e-10, rtol=1e-11), (exact, occt)
    model = build(kind, x, True)
    step = attempt(lambda: step_check(model, x, path, target))
    mesh = attempt(lambda: mesh_check(model, x, target))
    def bounds():
        actual = cq.Compound.makeCompound(cq.importers.importStep(str(path)).vals())
        a, b = boundary(target, actual), boundary(actual, target)
        return dict(forward=a, reverse=b, ok=max(a["max_mm"], b["max_mm"]) < 1e-6)
    checks = attempt(bounds) if step.get("valid") else dict(ok=False)
    gradient = attempt(lambda: check_model(model, x, 192, ref, lambda z: formula(kind, z)))
    return dict(analytic=exact, occt=occt, step=step, mesh=mesh, gradient=gradient, boundary=checks,
                ok=all(q["ok"] for q in (step, mesh, checks, gradient)))


if __name__ == "__main__":
    out = Path(sys.argv[1])
    data = dict(environment=environment(), parameters=PARAM, scale=SCALE, limits=LIMIT,
                segments=192, cases={})
    for kind in sys.argv[2:] or CASES:
        x = np.array([18., 2.25, 3.25, 4.])
        row = attempt(lambda: run(kind, x, SCRATCH/f"{out.stem}_{kind}.step"))
        row["x"] = x
        data["cases"][kind] = row
        print(kind, [bool(row.get(k, {}).get("ok")) for k in ("step", "mesh", "boundary", "gradient")],
              row.get("exception", "")[:100], flush=True)
        out.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))

"""Positive wall-crossing controls for the finite-tool exclusion."""
import json
from math import pi
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from ports import SCALE, LIMIT, attempt, boundary, check_model, environment, mesh_check
from ports import SCRATCH, serialize, step_check

PARAM = ["height", "wall", "half_width", "left"]


def build(kind, z, native):
    if native:
        m = solidgrad.Model()
        h, t, b, left = [m.param(k, float(v)) for k, v in zip(PARAM, z)]
        s = m.cylinder(16., h)
        if kind == "hollow":
            s = s.shell(t)
        return m.compile(s - m.cube(12., 2*b, h+4.).translate(left, -b, -2.))
    h, t, b, left = z
    obj = cq.Solid.makeCylinder(16., h)
    if kind == "hollow":
        obj = obj.cut(cq.Solid.makeCylinder(16.-t, h-2*t, (0., 0., t)))
    s = obj.cut(cq.Solid.makeBox(12., 2*b, h+4., (left, -b, -2.)))
    assert s.isValid() and len(s.Solids()) == len(s.Shells()) == 1
    return s


def formula(kind, z):
    h, t, b, left = z
    def part(r, height, sign):
        a = torch.asin(b/r)
        c = torch.sqrt(r*r-b*b)
        area = pi*r*r-(b*c+r*r*a-2*b*left)
        mx = -b*(r*r-left*left)+b**3/3
        # The slot runs across the entire part. Subtract the cutter
        # walls inside the cavity and add the remaining circular arc.
        perimeter = 2*r*(pi-a)+sign*2*(b+c-left)
        return area*height, 2*area+height*perimeter, mx*height
    v, s, m = part(16., h, 1)
    if kind == "hollow":
        vi, si, mi = part(16.-t, h-2*t, -1)
        v, s, m = v-vi, s+si, m-mi
    return torch.stack([v, s, m/v, h*0, h/2])


def run(kind, x, path, build=build, formula=formula, gradient_segments=192):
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
    gradient = attempt(lambda: check_model(model, x, gradient_segments, ref, lambda z: formula(kind, z)))
    return dict(analytic=exact, occt=occt, step=step, mesh=mesh, gradient=gradient, boundary=checks,
                ok=all(q["ok"] for q in (step, mesh, checks, gradient)))


if __name__ == "__main__":
    out = Path(sys.argv[1])
    data = dict(environment=environment(), parameters=PARAM, scale=SCALE, limits=LIMIT,
                segments=192, cases={})
    for kind in ("solid", "hollow"):
        x = np.array([18., 2.25, 2.5, 10.])
        row = attempt(lambda: run(kind, x, SCRATCH/f"{out.stem}_{kind}.step"))
        row["x"] = x
        data["cases"][kind] = row
        print(kind, [bool(row.get(k, {}).get("ok")) for k in ("step", "mesh", "boundary", "gradient")],
              row.get("exception", "")[:100], flush=True)
        out.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))

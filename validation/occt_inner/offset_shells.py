"""Independent closed-shell references. Inner and outer boundaries are both tested."""
import json
from math import pi
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from bore_grad import check_model, SCALE, LIMIT
from fixtures import boundary
from models import environment, serialize, SCRATCH
from operations import attempt, mesh_check, step_check

CASES = ["block", "bore", "cut", "pair", "tube", "cylinder", "frustum", "sphere", "torus"]
PARAM = ["radius", "height", "thickness"]


def native(kind, z):
    m = solidgrad.Model()
    r, h, t = [m.param(k, float(v)) for k, v in zip(PARAM, z)]
    if kind in ("block", "bore", "pair"):
        s = m.sketch().rect(-16., -12., 32., 24.)
        if kind == "bore":
            s = s.circle_hole(0., 0., r)
        elif kind == "pair":
            s = s.circle_hole(-7., 0., r/2).circle_hole(7., 0., r/2)
        stock = s.extrude(h)
    elif kind == "cut":
        stock = m.cube(32., 24., h).translate(-16., -12., 0.) - m.cylinder(r, h+2.).translate(0., 0., -1.)
    elif kind == "tube":
        stock = m.cylinder(15., h) - m.cylinder(r, h+2.).translate(0., 0., -1.)
    elif kind == "cylinder":
        stock = m.cylinder(r, h)
    elif kind == "frustum":
        stock = m.cone(r, r*.65, h)
    elif kind == "sphere":
        stock = m.sphere(r)
    elif kind == "torus":
        stock = m.torus(15., r)
    else:
        raise ValueError(kind)
    return m.compile(stock.shell(t))


def dimensions(kind, r, h, d):
    if kind == "frustum":
        slope = .35*r/h
        inset = d*(1+slope*slope)**.5
        return r-inset-slope*d, .65*r-inset+slope*d
    if kind in ("bore", "cut", "tube"):
        return [(0., r+d)]
    if kind == "pair":
        return [(-7., r/2+d), (7., r/2+d)]
    return []


def ref(kind, z):
    r, h, t = map(float, z)

    def solid(d):
        hh = h-2*d
        args = dimensions(kind, r, h, d)
        if kind == "sphere":
            return cq.Solid.makeSphere(r-d, angleDegrees1=-90)
        if kind == "torus":
            return cq.Solid.makeTorus(15., r-d)
        if kind == "frustum":
            return cq.Solid.makeCone(*args, hh, (0, 0, d))
        if kind in ("tube", "cylinder"):
            s = cq.Solid.makeCylinder((15. if kind == "tube" else r)-d, hh, (0, 0, d))
        else:
            s = cq.Solid.makeBox(32-2*d, 24-2*d, hh, (-16+d, -12+d, d))
        for x, radius in args:
            s = s.cut(cq.Solid.makeCylinder(radius, hh+2, (x, 0, d-1)))
        return s

    body = solid(0.).cut(solid(t))
    assert body.isValid() and len(body.Solids()) == 1 and len(body.Shells()) == 2
    return body


def formula(kind, z):
    r, h, t = z
    zero = t*0

    def values(d):
        hh = h-2*d
        a, b = 32-2*d, 24-2*d
        args = dimensions(kind, r, h, d)
        if kind == "sphere":
            return 4*pi*(r-d)**3/3, 4*pi*(r-d)**2, zero
        if kind == "torus":
            return 30*pi*pi*(r-d)**2, 60*pi*pi*(r-d), zero
        if kind == "frustum":
            u, v = args
            q = u*u+u*v+v*v
            volume = pi*hh*q/3
            area = pi*(u*u+v*v+(u+v)*torch.sqrt(hh**2+(u-v)**2))
            return volume, area, d+hh*(u*u+2*u*v+3*v*v)/(4*q)
        area, perimeter = a*b, 2*(a+b)
        if kind in ("tube", "cylinder"):
            radius = (15. if kind == "tube" else r)-d
            area, perimeter = pi*radius**2, 2*pi*radius
        for _, radius in args:
            area -= pi*radius**2
            perimeter += 2*pi*radius
        return area*hh, 2*area+perimeter*hh, h/2

    v, a, u = values(zero)
    w, b, y = values(t)
    return torch.stack([v-w, a+b, zero, zero, (v*u-w*y)/(v-w)])


def run(kind, x, path):
    body = ref(kind, x)
    m = native(kind, x)
    step = attempt(lambda: step_check(m, x, path, body))
    mesh = attempt(lambda: mesh_check(m, x, body))
    bounds = dict(ok=False)
    if step.get("valid"):
        actual = cq.importers.importStep(str(path)).val()
        a, b = boundary(body, actual), boundary(actual, body)
        bounds = dict(forward=a, reverse=b, ok=max(a["max_mm"], b["max_mm"]) < 1e-6)
    grad = attempt(lambda: check_model(m, x, 192, lambda z: ref(kind, z), lambda z: formula(kind, z)))
    return dict(step=step, mesh=mesh, boundary=bounds, gradient=grad, reference=body.Volume(),
                analytic=formula(kind, torch.tensor(x)).numpy(),
                ok=all(q["ok"] for q in (step, mesh, bounds, grad)))


if __name__ == "__main__":
    out = Path(sys.argv[1])
    cases = []
    for kind in sys.argv[2:] or CASES:
        x = np.array([8., 14., 1.25])
        row = attempt(lambda: run(kind, x, SCRATCH/f"{out.stem}_{kind}.step"))
        row.update(kind=kind, x=x)
        cases.append(row)
        print(kind, [row.get(k, {}).get("ok") for k in ("step", "mesh", "boundary", "gradient")],
              row.get("exception", "")[:120], flush=True)
        data = dict(environment=environment(), parameters=PARAM, gradient_segments=192,
                    scale=SCALE, limits=LIMIT, cases=cases)
        out.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in cases)))

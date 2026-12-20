"""Differentiate sharp cylindrical floors independently of the roundover."""
import json
from math import pi
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from arc_material import boundary
from bore_grad import check_model, LIMIT, SCALE
from models import SCRATCH, environment, serialize
from operations import attempt, mesh_check, step_check
from tolerances import inspect

KEYS = ["height", "opening_radius", "depth", "cx", "cy", "through_radius"]
CASES = {"top": [12., 4., 7., -7., 2.], "bottom": [12., 4., 7., -7., 2.],
         "counter": [12., 8., 5., -7., 2., 4.]}


def program(kind, t, angle=None):
    m = solidgrad.Model()
    rounded = len(t) > len(CASES[kind])
    params = zip(KEYS[:len(CASES[kind])], t)
    h, a, d, x, y, *extra = [m.param(k, float(v)) for k, v in params]
    plate = m.sketch().rect(-24., -16., 48., 32.).extrude(h)
    if extra:
        plate = plate - m.cylinder(extra[0], h+4.).translate(x, y, -2.)
    z = -2. if kind == "bottom" else h-d
    body = plate - m.cylinder(a, d+2.).translate(x, y, z)
    if rounded:
        body = body.fillet(m.param("blend", float(t[-1])))
    if angle is not None:
        body = body.rotate_axis((1., -2., 3.), m.param("angle", float(angle)))
    return m.compile(body)


def reference(kind, t):
    if len(t) > len(CASES[kind]):
        ref = cq.Workplane(obj=reference(kind, t[:-1])).edges().fillet(float(t[-1])).val()
        assert ref.isValid() and len(ref.Solids()) == len(ref.Shells()) == 1
        return ref
    h, a, d, x, y, *extra = map(float, t)
    plate = cq.Solid.makeBox(48., 32., h, (-24., -16., 0.))
    z, sign = (0., 1.) if kind == "bottom" else (h, -1.)
    plate = plate.cut(cq.Solid.makeCylinder(a, d, (x, y, z), (0., 0., sign)))
    if extra:
        plate = plate.cut(cq.Solid.makeCylinder(extra[0], h, (x, y, 0.)))
    assert plate.isValid() and len(plate.Solids()) == len(plate.Shells()) == 1
    return plate


def formula(kind, t):
    if len(t) > len(CASES[kind]):
        return rounded_formula(kind, t)
    h, a, d, x, y, *extra = t.unbind()
    b = extra[0] if extra else 0.
    gross = 48.*32.*h
    wide, narrow = pi*a*a*d, pi*b*b*(h-d)
    removed = wide + narrow
    volume = gross-removed
    area = 2*(48.*32.+80.*h)+2*pi*(a*d+b*(h-d)-b*b)
    z = d/2 if kind == "bottom" else h-d/2
    z_moment = gross*h/2-wide*z-narrow*(h-d)/2
    return torch.stack([volume, area, -x*removed/volume, -y*removed/volume, z_moment/volume])


def rounded_formula(kind, t):
    h, a, d, x, y, *extra = t[:-1].unbind()
    r = t[-1]
    # Steiner offsets of the rectangular core, including spherical corners.
    w, l, H = 48-2*r, 32-2*r, h-2*r
    gross = w*l*H+2*r*(w*l+w*H+l*H)+pi*r*r*(w+l+H)+4*pi*r**3/3
    area = 2*(w*l+w*H+l*H)+2*pi*r*(w+l+H)+4*pi*r*r
    # Slice the cavity from mouth to floor. At either end integrate
    # disks and their first moments using the quarter-circle angle.
    u, wt = np.polynomial.legendre.leggauss(32)
    phi = torch.tensor((u+1)*pi/4)
    weights = torch.tensor(wt*pi/4)
    def segment(radius, depth, blind):
        v = pi*radius**2*(depth-2*r)
        moment = v*depth/2
        surface = 2*pi*radius*(depth-2*r)-pi*(radius+r)**2
        surface = surface + (pi*(radius-r)**2 if blind else -pi*(radius+r)**2)
        for end in (False, True):
            rho = radius+(-r if end and blind else r)*(1-phi.cos())
            s = r*(1-phi.sin())
            dv = pi*rho**2*r*phi.cos()*weights
            v = v+dv.sum()
            moment = moment+(dv*(depth-s if end else s)).sum()
            surface = surface+2*pi*r*(rho*weights).sum()
        return v, moment, surface
    removed, moment, change = segment(a, d, True)
    if extra:
        v, m, s = segment(extra[0], h-d, False)
        removed, moment, change = removed+v, moment+d*v+m, change+s
    volume = gross-removed
    z = moment if kind == "bottom" else h*removed-moment
    return torch.stack([volume, area+change, -x*removed/volume, -y*removed/volume,
                        (gross*h/2-z)/volume])


def test(kind, t):
    p = program(kind, t)
    ref = reference(kind, t)
    step = SCRATCH / f"sharp_{kind}.step"
    data = dict(step=attempt(lambda: step_check(p, t, step, ref)),
                mesh=attempt(lambda: mesh_check(p, t, ref)),
                grad=attempt(lambda: check_model(p, t, 128, lambda z: reference(kind, z),
                                                 lambda z: formula(kind, z))))
    if data["step"].get("valid"):
        out = cq.importers.importStep(str(step)).val()
        a, b = boundary(out, ref), boundary(ref, out)
        tol = inspect(out)
        data["boundary"] = dict(to_ref=a, from_ref=b, imported=tol,
                                ok=max(a["max_mm"], b["max_mm"])<1e-6 and tol["max_mm"]<1e-5)
    data["ok"] = all(data.get(k, {}).get("ok") for k in ("step", "mesh", "grad", "boundary"))
    return data


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    data = dict(environment=environment(), segments=128, limits=LIMIT, scale=SCALE,
                metrics=["volume", "area", "cx", "cy", "cz"], cases=[])
    cases = list(CASES.items())
    if "--floor" in sys.argv[2:]:
        cases = [("top", CASES["top"]+[r]) for r in [1.9, 2., 2.1]]
    for kind, x in cases:
        names = KEYS[:len(x)]
        if "--rounded" in sys.argv[2:]:
            x = x+[1.]
            names = names+["blend"]
        elif "--floor" in sys.argv[2:]:
            names = KEYS[:5]+["blend"]
        row = attempt(lambda: test(kind, np.array(x)))
        row.update(kind=kind, x=x, parameters=names)
        g = row.get("grad", {})
        print(kind, row["ok"], row.get("exception", g.get("exception", "")),
              {k: max(max(q["relative"][k]) for q in g["probes"]) for k in LIMIT}
              if "probes" in g else "", flush=True)
        data["cases"].append(row)
        dest.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(row["ok"] for row in data["cases"])))

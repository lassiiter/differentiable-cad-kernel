"""Vary the endpoint of a circular segment prism through a half turn."""
from pathlib import Path
import json
import math
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from port_notch import run, SCRATCH, attempt, environment, serialize, LIMIT, SCALE
import trim_fields

NAMES = ["radius", "angle_deg", "height"]
N = 191  # Keep each subdivision count fixed at 180 degrees.


def make(kind, z, native):
    if native:
        m = solidgrad.Model()
        r, angle, h = [m.param(name, float(v)) for name, v in zip(NAMES, z)]
        a = angle*(math.pi/180)
        s = (m.sketch().move_to(r, 0).arc_to(r*solidgrad.cos(a), r*solidgrad.sin(a),
                                             center=(0., 0.), ccw=True).close())
        return m.compile(s.extrude(h))
    r, angle, h = z
    a = math.radians(angle)
    def point(u):
        return r*math.cos(u), r*math.sin(u)
    ref = (cq.Workplane("XY").moveTo(r, 0).threePointArc(point(a/2), point(a))
           .close().extrude(h).val())
    assert ref.isValid() and len(ref.Solids()) == 1
    return ref


def formula(kind, z):
    r, angle, h = z
    a = angle*(math.pi/180)
    area = r*r*(a-torch.sin(a))/2
    s = torch.sin(a/2)
    d = 2*r**3*s**3/(3*area)
    return torch.stack([area*h, 2*area+h*r*(a+2*s), d*torch.cos(a/2), d*s, h/2])


if __name__ == "__main__":
    out = Path(sys.argv[1])
    data = dict(environment=environment(), parameters=NAMES, gradient_segments=N,
                limits=LIMIT, scale=SCALE, field_limit=trim_fields.LIMIT, seed=trim_fields.SEED,
                cases={})
    for angle in (110.5, 180., 241.3):
        kind = f"arc{angle:g}"
        z = np.array([9., angle, 12.])
        path = SCRATCH/f"{out.stem}_{kind}.step"
        row = attempt(lambda: run(kind, z, path, make, formula, N))
        field = attempt(lambda: trim_fields.check_model(dict(kind=kind, x=z), N, "roundoff",
                                                       make(kind, z, True), NAMES))
        row.update(x=z, field=field, ok=row["ok"] and field["ok"])
        data["cases"][kind] = row
        print(kind, row["ok"], row.get("exception", ""),
              {k: v.get("exception", v["ok"]) for k, v in row.items() if isinstance(v, dict)})
        out.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(v["ok"] for v in data["cases"].values())))

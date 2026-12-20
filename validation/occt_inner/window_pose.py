"""Offset the window and rotate just the native cutting tool around the stock."""
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

import notch_depth as depth
from ports import LIMIT, SCALE, SCRATCH, attempt, environment, serialize

PARAM = depth.PARAM + ["mid_offset", "yaw_deg"]
TRIALS = [[20., 2.75, 3.1, 8., 6., -2., 37.], [15., 1.8, 2., 9.25, 5., 1., -118.]]


def build(kind, z, native):
    if native:
        m = solidgrad.Model()
        h, t, b, left, d, shift, yaw = [m.param(k, float(v)) for k, v in zip(PARAM, z)]
        s = m.cylinder(16., h)
        if kind == "hollow":
            s = s.shell(t)
        tool = m.cube(12., 2*b, d).translate(left, -b, (h-d)/2+shift)
        return m.compile(s - tool.rotate(0., 0., yaw))
    h, t, b, left, d, shift, yaw = z
    s = cq.Solid.makeCylinder(16., h)
    if kind == "hollow":
        s = s.cut(cq.Solid.makeCylinder(16.-t, h-2*t, (0., 0., t)))
    s = s.cut(cq.Solid.makeBox(12., 2*b, d, (left, -b, (h-d)/2+shift)))
    s = s.rotate((0., 0., 0.), (0., 0., 1.), yaw)
    assert s.isValid() and len(s.Solids()) == len(s.Shells()) == 1
    return s


def formula(kind, z):
    h, t, b, left, d, shift, yaw = z
    v, area, cx, _, cz = depth.formula(kind+"_window", z[:5])
    full = torch.pi*16**2*h
    if kind == "hollow":
        full = full-torch.pi*(16-t)**2*(h-2*t)
    a = torch.deg2rad(yaw)
    return torch.stack([v, area, cx*torch.cos(a), cx*torch.sin(a), cz-(full-v)*shift/v])


if __name__ == "__main__":
    out = Path(sys.argv[1])
    data = dict(environment=environment(), parameters=PARAM, scale=SCALE, limits=LIMIT,
                segments=192, cases={})
    for i, z in enumerate(TRIALS):
        for kind in ("solid", "hollow"):
            key = f"{kind}{i}"
            path = SCRATCH / f"{out.stem}_{key}.step"
            r = attempt(lambda: depth.run(kind, np.array(z), path, build, formula))
            r["x"] = z
            data["cases"][key] = r
            print(key, [r.get(k, {}).get("ok") for k in ("step", "mesh", "boundary", "gradient")],
                  r.get("exception", r.get("gradient", {}).get("exception", ""))[:180], flush=True)
            out.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))

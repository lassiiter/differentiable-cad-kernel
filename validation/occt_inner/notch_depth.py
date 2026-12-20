"""Finite-depth notch and side window. OCCT, integrals and gradient checks."""
import json
from math import pi
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from port_notch import run, SCALE, LIMIT, SCRATCH, attempt, environment, serialize

PARAM = ["height", "wall", "half_width", "left", "depth"]
CASES = [f"{stock}_{op}" for stock in ("solid", "hollow") for op in ("top", "bottom", "window")]


def build(kind, z, native):
    stock, op = kind.split("_")
    if native:
        m = solidgrad.Model()
        h, t, b, left, d = [m.param(k, float(v)) for k, v in zip(PARAM, z)]
    else:
        h, t, b, left, d = z
    lo, span = dict(top=(h-d, d+2), bottom=(-2., d+2), window=((h-d)/2, d))[op]
    if native:
        s = m.cylinder(16., h)
        if stock == "hollow":
            s = s.shell(t)
        return m.compile(s - m.cube(12., 2*b, span).translate(left, -b, lo))
    s = cq.Solid.makeCylinder(16., h)
    if stock == "hollow":
        s = s.cut(cq.Solid.makeCylinder(16.-t, h-2*t, (0., 0., t)))
    s = s.cut(cq.Solid.makeBox(12., 2*b, span, (left, -b, lo)))
    assert s.isValid() and len(s.Solids()) == len(s.Shells()) == 1
    return s


def formula(kind, z):
    stock, op = kind.split("_")
    h, t, b, left, d = z

    def layer(r, offset, sign):
        # All cuts meet the cavity, if present. A window is clear of both caps.
        height = h-2*offset
        span = d if op == "window" else d-offset
        mid = dict(top=h-offset-span/2, bottom=offset+span/2, window=h/2)[op]
        a, c = torch.asin(b/r), torch.sqrt(r*r-b*b)
        area = b*c + r*r*a - 2*b*left
        mx = b*(r*r-left*left) - b**3/3
        along = 2*(b+c-left)
        full = pi*r*r*height
        surf = 2*pi*r*(r+height) + span*(sign*along - 2*r*a)
        if sign < 0 or op == "window":
            surf = surf + 2*sign*area
        return sign*(full-span*area), surf, -sign*mx*span, sign*(full*h/2-span*area*mid)

    v, s, mx, mz = layer(16., 0., 1)
    if stock == "hollow":
        vi, si, xi, zi = layer(16.-t, t, -1)
        v, s, mx, mz = v+vi, s+si, mx+xi, mz+zi
    return torch.stack([v, s, mx/v, h*0, mz/v])


if __name__ == "__main__":
    out = Path(sys.argv[1])
    data = dict(environment=environment(), parameters=PARAM, scale=SCALE, limits=LIMIT,
                segments=192, cases={})
    for kind in sys.argv[2:] or CASES:
        x = np.array([18., 2.25, 2.5, 10., 7.])
        row = attempt(lambda: run(kind, x, SCRATCH/f"{out.stem}_{kind}.step", build, formula))
        row["x"] = x
        data["cases"][kind] = row
        print(kind, [bool(row.get(k, {}).get("ok")) for k in ("step", "mesh", "boundary", "gradient")],
              row.get("exception", row.get("gradient", {}).get("exception", ""))[:220], flush=True)
        out.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))

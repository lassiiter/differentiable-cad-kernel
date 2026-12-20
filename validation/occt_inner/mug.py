"""Check the hollow mug from test_gradcheck against independent OCCT operations."""
import json
from math import pi
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from port_notch import LIMIT, SCALE, SCRATCH, attempt, environment, run, serialize

PARAM = ["r_out", "h", "wall_t", "floor_t", "handle_r", "handle_t", "handle_w"]
TRIALS = dict(base=[40., 90., 5., 6., 22., 8., 12.],
              narrow=[33., 75., 3.2, 4., 17., 5., 9.],
              wide=[48., 106., 3.8, 7.5, 29., 9., 17.])


def build(kind, z, native):
    if native:
        m = solidgrad.Model()
        r, h, t, floor, radius, thick, width = [m.param(k, float(v)) for k, v in zip(PARAM, z)]
    else:
        r, h, t, floor, radius, thick, width = map(float, z)
    center = .52*h
    root, x = r-t/2, r+4.
    ro, ri = radius+thick/2, radius-thick/2
    if native:
        outer = m.cylinder(r, h, segments=32).rotate(0., 0., 180.)
        inside = m.cylinder(r-t, h-floor+5., segments=32).translate(0., 0., floor)
        sketch = m.frame(origin=(0., width/2, 0.), x_dir=(1., 0., 0.), y_dir=(0., 0., 1.)).sketch()
        handle = (sketch.move_to(root, center-ro).line_to(x, center-ro)
                  .arc_to(x, center+ro, center=(x, center), ccw=True)
                  .line_to(root, center+ro).line_to(root, center+ri).line_to(x, center+ri)
                  .arc_to(x, center-ri, center=(x, center), ccw=False)
                  .line_to(root, center-ri).close().extrude(width))
        return m.compile((outer | handle) - inside)
    # Build an annulus from two transverse cylinders, discard half by
    # intersection and add two boxes. Bore the cup before joining.
    assert root**2+(width/2)**2 < r*r and floor < center-ro < center+ro < h
    cup = cq.Solid.makeCylinder(r, h).cut(cq.Solid.makeCylinder(r-t, h, (0., 0., floor)))
    def cyl(rad):
        return cq.Solid.makeCylinder(rad, width, (x, -width/2, center), (0., 1., 0.))
    ring = cyl(ro).cut(cyl(ri))
    half = ring.intersect(cq.Solid.makeBox(ro+1., width+2., 2*ro+2., (x, -width/2-1., center-ro-1.)))
    arms = [cq.Solid.makeBox(x-root, width, thick, (root, -width/2, k))
            for k in (center-ro, center+ri)]
    ref = cup.fuse(*arms, half).clean()
    assert ref.isValid() and len(ref.Solids()) == len(ref.Shells()) == 1
    return ref


def formula(kind, z):
    r, h, t, floor, radius, thick, width = z
    c, x, b, inner = .52*h, r+4., width/2, r-t
    ro, ri = radius+thick/2, radius-thick/2
    alpha = torch.asin(b/r)
    clip = torch.sqrt(r*r-b*b)
    pad = width*x - (b*clip + r*r*alpha)
    arc = pi*(ro*ro-ri*ri)/2
    handle = 2*pad*thick + width*arc
    cup = pi*(r*r*h-inner*inner*(h-floor))
    volume = cup + handle
    area = 2*pi*(r*r+r*h+inner*(h-floor))
    area = area + 4*pad + 4*thick*(x-clip-r*alpha) + 2*arc + pi*(ro+ri)*width
    mx = 2*thick*(b*(x*x-r*r)+b**3/3) + width*(x*arc + 2*(ro**3-ri**3)/3)
    mz = c*handle + pi*(r*r*h*h-inner*inner*(h*h-floor*floor))/2
    return torch.stack([volume, area, mx/volume, h*0, mz/volume])


if __name__ == "__main__":
    out = Path(sys.argv[1])
    data = dict(environment=environment(), parameters=PARAM, scale=SCALE, limits=LIMIT,
                segments=192, cases={})
    for key in sys.argv[2:] or TRIALS:
        x = np.array(TRIALS[key])
        row = attempt(lambda: run(key, x, SCRATCH/f"{out.stem}_{key}.step", build, formula))
        row["x"] = x
        data["cases"][key] = row
        print(key, [bool(row.get(k, {}).get("ok")) for k in ("step", "mesh", "boundary", "gradient")],
              row.get("exception", row.get("gradient", {}).get("exception", ""))[:220], flush=True)
        out.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))

"""Post above an extruded shoulder with an independent OCCT cylinder intersection."""
import json
from math import pi
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from port_notch import SCRATCH, LIMIT, SCALE, attempt, environment, run, serialize

NAMES = ["height", "width", "radius", "rise", "cx", "cy"]
BASE = [36., 32., 5., 4., -.5, -8.]
CASES = dict(base=BASE, reverse=BASE, near=[36., 32., 5., 4., -2.95, -8.],
             tall=[42., 36., 4., 7., 1., 3.], rotated=BASE)


def make(kind, z, native):
    if native:
        m = solidgrad.Model()
        h, w, a, e, x, y = [m.param(name, float(v)) for name, v in zip(NAMES, z)]
    else:
        h, w, a, e, x, y = map(float, z)
    b = h-2.
    r = (15**2+b*b)/30.
    c = r-23.
    if native:
        body = (m.sketch(origin=(0, w/2, 0), y_dir=(0, 0, 1)).move_to(-23, 0)
                .line_to(23, 0).line_to(23, h).line_to(-8, h)
                .arc_to(-23, 2, center=(c, 2), ccw=True).close().extrude(w))
        post = m.cylinder(a, e+1).translate(x, y, h-1.)
        if kind == "rotated":
            body, post = [s.rotate(31., 0., 0.) for s in (body, post)]
        return m.compile((post | body) if kind == "reverse" else (body | post))

    assert x-a > -8. and x+a < 23. and abs(y)+a < w/2
    # Intersection includes the right edge of the top in our test range.
    assert abs(23.-c) < r-15.
    foot = cq.Solid.makeBox(46., w, 2., (-23., -w/2, 0.))
    blank = cq.Solid.makeBox(46., w, b, (-23., -w/2, 2.))
    arc = cq.Solid.makeCylinder(r, w+2., (c, -w/2-1., 2.), (0., 1., 0.))
    boss = cq.Solid.makeCylinder(a, e, (x, y, h))
    ref = foot.fuse(blank.intersect(arc), boss).clean()
    if kind == "rotated":
        ref = ref.rotate((0., 0., 0.), (1., 0., 0.), 31.)
    assert ref.isValid() and len(ref.Solids()) == len(ref.Shells()) == 1
    return ref


def formula(kind, z):
    h, w, a, e, x, y = z
    b = h-2.
    r = (15**2+b*b)/30.
    c = r-23.
    theta = torch.asin(b/r)
    integral = (b*(r-15.)+r*r*theta)/2
    area = 92.+(23.-c)*b+integral
    mx = ((23**2-c*c-r*r)*b + 2*c*integral + b**3/3)/2
    mz = 92.+2*(area-92.)+(23.-c)*b*b/2+(r**3-(r-15.)**3)/3
    post = pi*a*a*e
    volume = w*area+post
    surface = 2*area+w*(46.+h+31.+r*theta+2.)+2*pi*a*e
    cx, cy, cz = (w*mx+x*post)/volume, y*post/volume, (w*mz+(h+e/2)*post)/volume
    if kind == "rotated":
        t = z.new_tensor(31.*pi/180.)
        cy, cz = t.cos()*cy-t.sin()*cz, t.sin()*cy+t.cos()*cz
    return torch.stack([volume, surface, cx, cy, cz])


if __name__ == "__main__":
    out = Path(sys.argv[1])
    data = dict(environment=environment(), parameters=NAMES, cases={}, limits=LIMIT, scale=SCALE)
    for kind in sys.argv[2:] or CASES:
        z = np.array(CASES[kind])
        row = attempt(lambda: run(kind, z, SCRATCH/f"{out.stem}_{kind}.step", make, formula))
        row["x"] = z
        data["cases"][kind] = row
        print(kind, row["ok"], row.get("exception", ""),
              {k:v.get("exception", v["ok"]) for k,v in row.items() if isinstance(v, dict)})
        out.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))

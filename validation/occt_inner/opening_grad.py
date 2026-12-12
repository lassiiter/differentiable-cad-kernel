"""Independent convex polygon offsets for all-edge through-opening blends."""
import json
from math import pi
from pathlib import Path
import sys

import numpy as np
import torch

from bore_grad import check_model, LIMIT, SCALE
from models import environment, serialize
from openings import CASES, NAMES, X, points, program, reference
from operations import attempt


def formula(kind, t):
    h, w, l, x, y, r = t.unbind()
    a, b, H = 48-2*r, 32-2*r, h-2*r
    volume = a*b*H + 2*r*(a*b+a*H+b*H) + pi*r*r*(a+b+H) + 4*pi*r**3/3
    area = 2*(a*b+a*H+b*H)+2*pi*r*(a+b+H)+4*pi*r*r
    u, wt = np.polynomial.legendre.leggauss(32)
    angle, weights = torch.tensor((u+1)*pi/4), torch.tensor(wt*pi/4)
    mx = my = 0.
    loops = [(kind, w, l, x, y)]
    if kind=="pair":
        loops.append(("rectangle", t.new_tensor(8.), t.new_tensor(12.), 10., -2.))
    for name, width, length, cx, cy in loops:
        # Erode the sharp polygon inward by r. At each vertex the two
        # trim lengths equal r*tan(exterior_angle/2). The void sections
        # are round offsets of that core with radius between r and 2r.
        q = torch.stack([torch.stack(p) for p in points(name, width, length, 0., 0.)])
        nxt = q.roll(-1, 0)
        def cross(a, b):
            return a[:, 0]*b[:, 1]-a[:, 1]*b[:, 0]
        edge = nxt-q
        size = edge.norm(dim=1)
        tang = edge/size[:, None]
        prev = tang.roll(1, 0)
        k = (cross(prev,tang)/(1+(prev*tang).sum(1))).sum()
        core = cross(q,nxt).sum()/2-size.sum()*r+k*r*r
        perimeter = size.sum()-2*k*r
        def section(d):
            return core+perimeter*d+pi*d*d
        rho = r*(2-angle.cos())
        removed = section(r)*H+2*r*(weights*section(rho)*angle.cos()).sum()
        volume = volume-removed
        area = (area-2*section(2*r)+(perimeter+2*pi*r)*H
                +2*r*(weights*(perimeter+2*pi*rho)).sum())
        mx, my = mx-cx*removed, my-cy*removed
    # Use the independent OCCT stencils for asymmetric centroids.
    if kind in ("pentagon", "triangle"):
        return torch.stack([volume, area])
    return torch.stack([volume, area, mx/volume, my/volume, h/2])


if __name__=="__main__":
    dest = Path(sys.argv[1])
    n = 192 if "--dense" in sys.argv[2:] else 128
    data = dict(environment=environment(), segments=n, scale=SCALE, limits=LIMIT,
                metrics=["volume","area","cx","cy","cz"], parameters=NAMES, cases=[])
    for kind in ([arg for arg in sys.argv[2:] if arg!="--dense"] or CASES):
        row = attempt(lambda: check_model(program(kind,X), X, n, lambda t: reference(kind,t),
                                          lambda t: formula(kind,t)))
        row.update(kind=kind, x=X)
        print(kind, row["ok"], row.get("exception",""),
              {k: max(max(q["relative"][k]) for q in row["probes"]) for k in LIMIT}
              if "probes" in row else "",flush=True)
        data["cases"].append(row)
        dest.write_text(json.dumps(data,indent=2,default=serialize,allow_nan=False)+"\n")
    raise SystemExit(int(not all(q["ok"] for q in data["cases"])))

"""Independent section integral for a six-arc extrusion with reentrant corners."""
from collections import Counter
import json
import math
from pathlib import Path
import sys

import numpy as np

from arc_blend import CENTERS, POINTS, reference
from models import environment, serialize

PI = math.pi


def turn(a, b):
    return math.atan2(a[0]*b[1]-a[1]*b[0], a@b)


def sections(h, r):
    centers = CENTERS
    radii = np.linalg.norm(POINTS-centers, axis=1)
    assert min(radii) > r and h > 2*r
    arcs = []
    corners = []
    for i, p in enumerate(POINTS):
        a, b = centers[i-1], centers[i]
        angle = turn(p-a, p-b)
        assert -PI < angle < 0
        # Exterior center tangent to both circles. Pick the intersection
        # continuing the existing concave corner.
        u, v = radii[i-1]+r, radii[i]+r
        d = np.linalg.norm(b-a)
        e = (b-a)/d
        x = (d*d+u*u-v*v)/(2*d)
        y = math.sqrt(u*u-x*x)
        q = min([a+x*e+s*y*np.array([-e[1], e[0]]) for s in [1, -1]],
                key=lambda z: np.linalg.norm(z-p))
        corners.append(q)
    for i, c in enumerate(centers):
        j = (i+1) % len(centers)
        q, t = corners[i], corners[j]
        w = turn(q-c, t-c)
        g = turn(c-t, centers[j]-t)
        assert 0 < w < PI and -PI < g < 0
        arcs.append((c, radii[i], w, (q-c)/(radii[i]+r)))
        arcs.append((t, r, g, (c-t)/(radii[i]+r)))

    def profile(inset):
        area = length = angle = 0.
        points = []
        for c, size, w, start in arcs:
            radius = size-math.copysign(inset, w)
            assert radius > 0
            end = math.cos(w)*start+math.sin(w)*np.array([-start[1], start[0]])
            points.append((c+radius*start, c+radius*end))
            delta = radius*(end-start)
            area += .5*(radius*radius*w+c[0]*delta[1]-c[1]*delta[0])
            length += radius*abs(w)
            angle += w
        gap = max(np.linalg.norm(p[0]-points[i-1][1]) for i, p in enumerate(points))
        assert gap < 1e-9 and abs(angle-2*PI) < 1e-10
        return dict(area=area, perimeter=length, max_gap=gap)

    outer = profile(0.)
    cap = profile(r)
    a, l = outer["area"], outer["perimeter"]
    assert abs(cap["area"]-(a-l*r+PI*r*r)) < 1e-8
    area = 2*cap["area"]+(h-2*r)*l+2*r*(l*PI/2-2*PI*r*(PI/2-1))
    volume = h*a-2*l*r*r*(1-PI/4)+2*PI*r**3*(5/3-PI/2)
    return dict(volume=volume, area=area, outer=outer, cap=cap, arcs=arcs)


def sample(x):
    model = sections(*x)
    ref = reference(x)
    expected = np.array([model["volume"], model["area"]])
    measured = np.array([ref.Volume(), ref.Area()])
    return dict(x=x, analytic=expected, occt=measured, relative=abs(measured/expected-1),
                surfaces=Counter(f.geomType() for f in ref.Faces()))


def run(x):
    central = sample(x)
    probes = []
    for h in [1e-3, 5e-4]:
        for k, d in enumerate(h*np.eye(2)):
            plus, minus = sample(x+d), sample(x-d)
            fd = {key: (plus[key]-minus[key])/(2*h) for key in ["analytic", "occt"]}
            probes.append(dict(k=k, h=h, plus=plus, minus=minus, fd=fd,
                               relative=abs(fd["occt"]/fd["analytic"]-1)))
    return dict(central=central, profile=sections(*x), probes=probes)


if __name__ == "__main__":
    result = dict(environment=environment(), cases=[])
    for t in [[18., 4.], [14., 2.], [26., 5.]]:
        row = run(np.array(t))
        result["cases"].append(row)
        print(t, row["central"]["relative"], np.max([p["relative"] for p in row["probes"]]))
        Path(sys.argv[1]).write_text(json.dumps(result, indent=2, default=serialize, allow_nan=False)+"\n")

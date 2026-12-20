"""Compare requested density, analytic inscribed polygons and OCCT solid moments."""
import json
import math
from pathlib import Path
import sys

import solidgrad
import numpy as np
import torch
from scipy.spatial import cKDTree

from arc_blend import CENTERS, ENDS, POINTS, program, reference
from models import environment, exact, moments, serialize
import operations as ops

COUNTS = [64, 128, 192, 256, 320, 384, 512]


def polygon(n, h):
    # The sketch stores eight equal-angle edges per arc. Each edge is
    # sampled uniformly by the differentiable capture, with an integer
    # number of chords sufficient for the requested full-circle density.
    points = []
    for a, b, c in zip(POINTS, ENDS, CENTERS):
        p, q = a-c, b-c
        theta = math.atan2(p[0]*q[1]-p[1]*q[0], p@q)
        count = 8*math.ceil(n*theta/(8*math.tau)-1e-9)
        t = theta*np.arange(count)/count
        points.append(c+np.outer(np.cos(t), p)+np.outer(np.sin(t), [-p[1], p[0]]))
    a = np.vstack(points)
    b = np.roll(a, -1, axis=0)
    # Independent planar Green integrals for the polygon and uniform height.
    cross = a[:, 0]*b[:, 1]-a[:, 1]*b[:, 0]
    area = cross.sum()/2
    center = cross@(a+b)/(6*area)
    xx, yy = cross@(a*a+a*b+b*b)/(12*area)-center**2
    xy = cross@(a[:, 0]*b[:, 1]+a[:, 1]*b[:, 0]+2*(a[:, 0]*a[:, 1]+b[:, 0]*b[:, 1]))
    xy = xy/(24*area)-center.prod()
    return a, np.array([h*area, *center, h/2, xx, xy, 0., yy, 0., h*h/12])


def probe(kind, n):
    ops.SEGMENTS = n
    if kind == "arc":
        x = np.array([18.])
        model = program(CENTERS, False)
        ref = reference(x)
        expected, target = polygon(n, x[0])
    else:
        x = np.array([6.])
        m = solidgrad.Model()
        model = m.compile(ops.build("Cylinder", m.param("r", x[0]), m))
        ref = ops.reference("Cylinder", x[0])
        expected = None
        target = None

    mesh = ops.mesh_check(model, x, ref)
    t = torch.tensor(x, dtype=torch.float64, requires_grad=True)
    v, f, _ = model(t, circle_segments=n, mesh_dtype=torch.float64)
    y = moments(v, f)
    grad = torch.autograd.grad(y[0], t)[0].item()
    pos = v.detach().numpy()
    exact_y = exact(ref)
    row = dict(request=n, mesh=mesh, occt=exact_y, volume_grad=grad)
    if expected is None:
        # Use the actual ring to measure resolution and check the
        # derivative independently of whether the requested count was met.
        rim = pos[(abs(pos[:, 2]) < 1e-8) & (np.abs(np.linalg.norm(pos[:, :2], axis=1)-x[0]) < 1e-8)]
        k = len(rim)
        ideal = k*math.sin(math.tau/k)*15*x[0]
        expected_grad = math.tau*15*x[0]
        row.update(rim_count=k, count_met=k >= n)
    else:
        rim = pos[abs(pos[:, 2]) < 1e-8, :2]
        distances, indices = cKDTree(rim).query(expected)
        delta = y.detach().numpy()-target
        row.update(rim_count=len(rim), expected_count=len(expected), polygon=target,
                   polygon_error=delta, max_distance=distances.max(),
                   count_met=len(expected) == len(rim) == len(np.unique(indices)))
        ideal = target[0]/x[0]
        expected_grad = exact_y[0]/x[0]
    row.update(ideal_grad=ideal, occt_grad=expected_grad, grad_abs=abs(grad-ideal),
               occt_grad_rel=abs(grad/expected_grad-1))
    row["ok"] = (row["count_met"] and row["grad_abs"] < 1e-7 and mesh["bad_directed_edges"] == 0
                 and mesh["min_area"] > 1e-12 and (n < 256 or mesh["ok"])
                 and (expected is None or (distances.max() < 1e-8 and max(abs(delta)) < 1e-7)))
    return row


if __name__ == "__main__":
    data = dict(environment=environment(), limits=ops.LIMITS, cases={})
    for kind in ["arc", "cylinder"]:
        cases = data["cases"][kind] = []
        for n in COUNTS:
            row = ops.attempt(lambda: probe(kind, n))
            cases.append(row)
            print(kind, n, row["ok"], row.get("rim_count"), row.get("expected_count"),
                  row.get("exception", row.get("grad_abs")), flush=True)
            Path(sys.argv[1]).write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for rows in data["cases"].values() for r in rows)))

"""Separate the angular discretization of a curved handle from the rest of the mesh."""
import json
from pathlib import Path
import sys

import numpy as np
import torch

from models import exact, moments, environment, serialize
from mug import TRIALS, build


def raw(y):
    v, c = y[0], y[1:4]
    return v*np.r_[1., c, y[4:]+np.outer(c, c)[np.triu_indices(3)]]


def central(y):
    v = y[0]
    c = y[1:4]/v
    return np.r_[v, c, y[4:]/v-np.outer(c, c)[np.triu_indices(3)]]


def band_error(v, x):
    # The exposed half annulus has a constant extrusion along Y. Integrate
    # each rail as a fan of triangles and subtract from an exact half disk.
    r, h, _, _, a, t, w = x
    origin = np.array([r+4., .52*h])
    q = v[:, [0, 2]]-origin
    rims = []
    delta = np.zeros(10)
    for sign in (1, -1):
        radius = a+sign*t/2
        on = (q[:, 0] >= -1e-9) & (abs(np.linalg.norm(q, axis=1)-radius) < 1e-8)
        arcs = [q[on & (abs(v[:, 1]-y) < 1e-9)] for y in (-w/2, 0., w/2)]
        arcs = [p[np.argsort(np.arctan2(p[:, 1], p[:, 0]))] for p in arcs]
        p = arcs[0]
        # The middle row excludes the two generator endpoints at the arms.
        assert p.shape == arcs[-1].shape and abs(arcs[-1]-p).max() < 1e-8
        assert arcs[1].shape == p[1:-1].shape and abs(arcs[1]-p[1:-1]).max() < 1e-8
        assert abs(p[[0, -1]]-[[0., -radius], [0., radius]]).max() < 1e-8
        u, b = p[:-1], p[1:]
        area = (u[:, 0]*b[:, 1]-u[:, 1]*b[:, 0])/2
        assert np.all(area > 0)
        s = u+b
        m = np.pi*radius**2/2-area.sum()
        first = np.array([2*radius**3/3, 0.])-area@s/3
        second = np.pi*radius**4/8*np.eye(2)-sum(k.T@(area[:, None]*k) for k in (u, b, s))/12
        second += np.outer(origin, first)+np.outer(first, origin)+m*np.outer(origin, origin)
        first += m*origin
        delta += sign*w*np.array([m, first[0], 0., first[1], second[0, 0], 0.,
                                  second[0, 1], m*w*w/12, 0., second[1, 1]])
        rims.append(dict(radius=radius, spans=len(area),
                         sag_mm=radius-np.linalg.norm(s/2, axis=1).min()))
    return rims, delta


def check(model, x, ref, n):
    v, f, _ = model(torch.tensor(x), circle_segments=n, height_segments=2, mesh_dtype=torch.float64)
    y = moments(v, f).numpy()
    rims, delta = band_error(v.numpy(), x)
    full = central(raw(y)+delta)
    return dict(segments=n, vertices=len(v), rails=rims, mesh_error=y-ref,
                delta_raw=delta, remaining_error=full-ref)


if __name__ == "__main__":
    out = Path(sys.argv[1])
    data = dict(environment=environment(), cases={})
    for kind, x in TRIALS.items():
        ref = exact(build(kind, x, False))
        model = build(kind, x, True)
        rows = [check(model, x, ref, n) for n in (20, 128, 192, 256, 384)]
        data["cases"][kind] = dict(x=x, target=ref, rows=rows)
        for row in rows:
            print(kind, row["segments"], [r["spans"] for r in row["rails"]],
                  max(abs(row["mesh_error"][4:])), max(abs(row["remaining_error"][4:])))
    out.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")

"""Predict mesh sensitivities with the angular samples held fixed."""
import json
import math
from pathlib import Path
import sys

import solidgrad
import numpy as np
import torch

from hub import NAMES, SEGMENTS, X, build
from models import environment, serialize


def ring(vertices, radius, z, cx=0., cy=0.):
    xyz = vertices - [cx, cy, z]
    radial = np.linalg.norm(xyz[:, :2], axis=1)
    pts = xyz[(abs(radial-radius) < 1e-6) & (abs(xyz[:, 2]) < 1e-6)]
    angles = np.sort(np.arctan2(pts[:, 1], pts[:, 0]))
    delta = np.diff(angles, append=angles[0]+math.tau)
    assert delta.min() > 0 and delta.max() < .2
    return dict(n=len(pts), radius=radius, center=[cx, cy, z],
                min_angle=delta.min(), max_angle=delta.max(),
                area=.5*radius**2*np.sin(delta).sum(),
                perimeter=2*radius*np.sin(delta/2).sum())


def main(source, output):
    raw = json.loads(Path(source).read_text())
    assert raw["environment"] == environment() and raw["x"] == X.tolist()
    m = solidgrad.Model()
    p = m.compile(build(*[m.param(k, v) for k, v in zip(NAMES, X)], m))
    v = p(torch.tensor(X, dtype=torch.float64), circle_segments=SEGMENTS,
          mesh_dtype=torch.float64)[0].numpy()
    r, h = X
    outer = ring(v, 35., 0.)
    shaft = ring(v, 15., 30.)
    holes = [ring(v, r, 0., 25*math.cos(a), 25*math.sin(a))
             for a in np.arange(6)*math.tau/6]
    a = sum(q["area"] for q in holes)
    length = sum(q["perimeter"] for q in holes)
    jac = np.array([[-2*h*a/r, outer["area"]-shaft["area"]-a],
                    [(h*length-4*a)/r, outer["perimeter"]-shaft["perimeter"]+length]])
    error = abs(np.array(raw["autograd"])/jac-1)
    data = dict(outer=outer, shaft=shaft, holes=holes, predicted=jac,
                relative_error=error, ok=bool(error.max() < 1e-7))
    Path(output).write_text(json.dumps(data, default=serialize, allow_nan=False, indent=2)+"\n")
    print(jac, error)
    return int(not data["ok"])


if __name__ == "__main__":
    raise SystemExit(main(*sys.argv[1:]))

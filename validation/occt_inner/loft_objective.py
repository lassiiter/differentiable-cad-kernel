"""Standalone replay of the renderer's squared-vertex objective on a ruled shoulder."""

import argparse
import json
import math
from pathlib import Path

import solidgrad
import numpy as np
import torch

from models import environment


def program(n):
    model = solidgrad.Model()
    height = model.param("height", 200., bounds=(100., 300.))
    radius = model.param("radius", 48., bounds=(25., 60.))
    aspect = model.param("depth_ratio", .6, bounds=(.3, 1.2))
    profiles = []
    for scale, fraction, ratio in [(1., 0., aspect), (.92, .28, aspect), (1., .6, aspect),
                                    (.45, .82, 1.), (.45, 1., 1.)]:
        angles = [i*math.tau/n for i in range(n)]
        a = scale*radius
        profiles.append(dict(origin=(0., 0., height*fraction),
                             points=[(a*math.cos(t), a*ratio*math.sin(t)) for t in angles]))
    return model.compile(model.loft(profiles))


def study(n):
    p = program(n)
    x = torch.tensor([200., 48., .6], dtype=torch.float64, requires_grad=True)
    def evaluate(t, dtype=torch.float64):
        v, f, _ = p(t, circle_segments=96, height_segments=2, mesh_dtype=dtype)
        return v.square().sum(), len(v), len(f)
    fd = []
    with torch.no_grad():
        for i, h in enumerate([.001, .001, .00001]):
            e = torch.zeros_like(x)
            e[i] = h
            fd.append(float((evaluate(x+e)[0]-evaluate(x-e)[0])/(2*h)))
    for dtype in (torch.float32, torch.float64):
        loss, vertices, triangles = evaluate(x, dtype)
        row = dict(n=n, dtype=str(dtype), vertices=vertices, triangles=triangles,
                   parameters=x.tolist(), fresh_fd=fd, ok=False)
        try:
            g = torch.autograd.grad(loss, x)[0].tolist()
            row.update(gradient=g, ok=bool(np.allclose(g, fd, rtol=1e-6, atol=1e-5)))
        except solidgrad.SolidGradError as exc:
            row["error"] = str(exc)
        yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = [row for n in (16, 32) for row in study(n)]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(dict(environment=environment(), rows=rows), indent=2,
                                      allow_nan=False)+"\n", encoding="utf8")
    print([(r["n"], r["dtype"], r["ok"]) for r in rows])
    assert all(r["ok"] for r in rows)

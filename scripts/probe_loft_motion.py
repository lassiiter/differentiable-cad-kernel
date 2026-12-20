"""Measure whether the local probe size changes a loft's derivative outcome."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import torch

import solidgrad as dc
import solidgrad._solidgrad


def program(r, k):
    m = dc.Model()
    r, k, h = m.param("scale", r), m.param("twist", k), m.param("height", 10.)
    points = [(-3., -2.), (3., -2.), (3., 2.), (-3., 2.)]
    upper = [(r*x-k*y, r*y+k*x) for x, y in points]
    return m.compile(m.loft([dict(points=points), dict(points=upper, origin=(0., 0., h))]))


def run(r, k, step):
    p = program(r, k)
    theta = p.initial_theta(dtype=torch.float64, requires_grad=True)
    row = dict(r=r, k=k, probe_h=step)
    # Integral from 0 to 1 of (1-t+rt)^2 + (kt)^2, times height and base area.
    area = 8*(1+r+r*r+k*k)
    row.update(expected_mm3=10*area, expected_grad=[80*(1+2*r), 160*k, area])
    try:
        v, f, meta = p.forward(theta, circle_segments=32, mesh_dtype=torch.float64, probe_h=step)
        a, b, c = v[f.long()].unbind(1)
        volume = (a*torch.cross(b, c, dim=1)).sum()/6
        row.update(vertices=len(v), census=meta.census, volume_mm3=volume.item())
        grad, = torch.autograd.grad(volume, theta)
        err = (grad - theta.new_tensor(row["expected_grad"])).abs().max().item()
        row.update(gradient=grad.tolist(), absolute_error=err,
                   outcome="pass" if err < 1e-6 else "inaccurate")
    except dc.SolidGradError as exc:
        row.update(outcome=type(exc).__name__, error=str(exc))
    return row


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = [run(r, k, step) for r in (2., -2.)
            for k in (0., 1e-7, 1e-6, 1e-5, 1e-4, .01, .1, .5)
            for step in (1e-4, 1e-6, 1e-8)]
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=rows)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    for r in (2., -2.):
        for k in sorted({row["k"] for row in rows}):
            print(r, k, [row["outcome"] for row in rows if row["r"] == r and row["k"] == k])


if __name__ == "__main__":
    main()

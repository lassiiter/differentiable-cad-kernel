"""Differentiate ideal helical samples to isolate path, section and diagonal errors."""

import argparse
import json
import math
from pathlib import Path

import torch

from probe_helix_motion import cases, expected, header, witness


def sample(spec, nu, nv):
    t = torch.tensor(spec, dtype=torch.float64, requires_grad=True)
    r, radius, height, turns = t
    u = torch.arange(nu, dtype=t.dtype)[None, :]*(math.tau/nu)
    v = torch.linspace(0., 1., nv+1, dtype=t.dtype)[:, None]
    theta = math.tau*turns*v
    run = math.tau*turns*radius
    length = torch.hypot(run, height)
    rho = radius+r*u.cos()
    offset = r*u.sin()/length
    x = rho*theta.cos()-height*offset*theta.sin()
    y = rho*theta.sin()+height*offset*theta.cos()
    z = height*v-run*offset
    p = torch.stack((x, y, z), -1)
    a, c = p[:-1], p[1:]
    b, d = a.roll(-1, 1), c.roll(-1, 1)

    def det(i, j, k):
        return (i*torch.linalg.cross(j, k)).sum(-1)

    def cap(ring):
        return det(ring[0].expand_as(ring[1:-1]), ring[1:-1], ring[2:]).sum()

    ends = cap(p[-1])-cap(p[0])
    left = det(a, b, c)+det(b, d, c)
    right = det(a, b, d)+det(a, d, c)
    i, j = torch.arange(nu)[None, :], torch.arange(nv)[:, None]
    target, rates = expected((*spec, 6.))
    result = dict(section=nu, path=nv)
    for name, values in (("fixed", left), ("opposite", right),
                         ("section_alternate", torch.where(i % 2 == 0, left, right)),
                         ("path_alternate", torch.where(j % 2 == 0, left, right))):
        value = (ends+values.sum())/6
        grad, = torch.autograd.grad(value, t, retain_graph=True)
        result[name] = dict(volume=float(value.detach()), rates=grad.tolist(),
                            relative=[float(value.detach())/target-1.] +
                            [x/y-1. for x, y in zip(grad.tolist(), rates[:4], strict=True)])
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    for spec in cases():
        if witness(*spec)["clearance"] <= 0:
            continue
        panels = 1+int(abs(spec[3])*8+.5)
        rows = [sample(spec, 8*a, panels*b) for a in (3, 6, 12) for b in (3, 6, 8, 12, 18)]
        data["rows"].append(dict(spec=spec, grids=rows))
        print(spec, rows[6], flush=True)
    args.output.write_text(json.dumps(data, allow_nan=False)+"\n")

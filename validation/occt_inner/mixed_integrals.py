"""Independent parallel-body formula for convex filleted prismatic stock."""
import json
from math import pi
from pathlib import Path
import sys

import numpy as np
import torch

from mixed import KINDS, X, metrics, program, reference
from models import environment, serialize
from operations import attempt


def parallel_body(kind, t):
    h, r, a = t[:3].unbind()
    b, c = 18., 6.
    # Planar area and perimeter after erosion by the fillet radius.
    w = a-r
    if kind == "stadium":
        area = pi*w*w + 4*b*w
        perimeter = 2*pi*w + 4*b
    elif kind == "rounded_box":
        area = 4*(b-r)*w - (4-pi)*(c-r)**2
        perimeter = 4*(a+b-2*c) + 2*pi*(c-r)
    elif kind == "arch":
        area = 2*(b-r)*w + pi*w*w/2
        perimeter = 2*(b-r) + (pi+2)*w
    elif kind in ("half_disk", "chord", "split_chord"):
        cut = r if kind == "half_disk" else r+t[3]
        angle = torch.acos(cut/w)
        d = torch.sqrt(w*w-cut*cut)
        area = w*w*angle - cut*d
        perimeter = 2*(w*angle+d)
    elif kind == "lens":
        offset = .4*a
        angle = torch.acos(offset/w)
        d = torch.sqrt(w*w-offset*offset)
        area = 2*(w*w*angle-offset*d)
        perimeter = 4*w*angle
    else:
        raise ValueError(kind)
    # At height z measured from a torus equator toward its nearest
    # cap, the planar dilation is sqrt(r^2-z^2). Integrate its area
    # and differentiate the parallel volume at fixed eroded core.
    length = h-2*r
    volume = (area+perimeter*r+pi*r*r)*length + 2*area*r + pi*perimeter*r*r/2 + 4*pi*r**3/3
    surface = (perimeter+2*pi*r)*length + 2*area + pi*perimeter*r + 4*pi*r*r
    return torch.stack([volume, surface])


def check(kind, x, n):
    t = torch.tensor(x, requires_grad=True)
    model = program(kind, x)
    v, f, _ = model(t, circle_segments=n, mesh_dtype=torch.float64)
    mesh = metrics(v, f)
    y = parallel_body(kind, t)
    def jac(vals):
        return np.stack([torch.autograd.grad(q, t, retain_graph=True)[0].numpy() for q in vals])
    expected, native = jac(y), jac(mesh)
    def solid(theta):
        ref = reference(kind, theta)
        return np.array([ref.Volume(), ref.Area()])
    h = 1e-4
    occt = solid(x)
    fd = np.stack([(solid(x+e)-solid(x-e))/(2*h) for e in h*np.eye(3)]).T
    value_err = abs(occt/y.detach().numpy()-1)
    fd_err = abs(fd/expected-1)
    grad_err = abs(native/expected-1)
    mesh_err = abs(mesh.detach().numpy()/y.detach().numpy()-1)
    return dict(x=x, kind=kind, segments=n, h=h, analytic=y.detach().numpy(), reference=occt,
                native=mesh.detach().numpy(), expected_grad=expected, occt_fd=fd, native_grad=native,
                occt_relative=value_err, fd_relative=fd_err, grad_relative=grad_err,
                mesh_relative=mesh_err, ok=value_err.max()<1e-10 and fd_err.max()<1e-7
                and grad_err.max()<.002 and mesh_err.max()<.001)


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    data = dict(environment=environment(), parameters=["height", "fillet", "half width"],
                metrics=["volume", "area"], cases=[])
    for kind in (sys.argv[2:] or KINDS):
        for x, n in [(X, 128), (np.array([21., 3.6, 15.]), 192),
                     (np.array([11., 1.6, 9.]), 192)]:
            row = attempt(lambda: check(kind, x, n))
            print(kind, x, row["ok"], row.get("exception", ""),
                  np.max(row.get("grad_relative", [0.])), flush=True)
            data["cases"].append(row)
            dest.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"])))

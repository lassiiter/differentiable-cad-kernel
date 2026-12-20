"""Regression for the renderer mean-radius discrepancy and interior row transport."""

import argparse
import json
from pathlib import Path

import solidgrad
import numpy as np
import torch

from models import environment, serialize


def check(x, layers, cylinder=False, revolve=False):
    m = solidgrad.Model()
    args = [m.param(name, v) for name, v in zip("abh", x)]
    if revolve:
        a, b, h = args
        body = m.revolve([(0., 0.), (a, 0.), (b, h), (0., h)])
    else:
        body = m.cylinder(*args, segments=96) if cylinder else m.cone(*args, segments=96)
    p = m.compile(body)
    theta = torch.tensor(x, dtype=torch.float64, requires_grad=True)
    def forward(t):
        return p.forward_with_normals(t, circle_segments=64, height_segments=layers,
                                      mesh_dtype=torch.float64, retain_handle=True)
    v, _, n, _, _, meta = forward(theta)
    cap = meta.handle
    rng = np.random.default_rng(316)
    w = torch.tensor(rng.standard_normal(v.shape)/len(v)**.5)
    q = torch.tensor(rng.standard_normal(n.shape)/len(n)**.5)
    def objectives(v, n):
        return torch.stack([v[:, :2].norm(dim=1).mean(), (v*w).sum(), (n*q).sum()])
    values = objectives(v, n)
    jac = torch.stack([torch.autograd.grad(y, theta, retain_graph=True)[0] for y in values]).numpy()
    # The two cap centers have zero radius. Each of the remaining 64*(layers+1)
    # positions is sampled uniformly along a straight generator.
    count = 64*(layers+1)
    expected = np.array([1., 0.] if cylinder else [.5, .5, 0.])*count/(count+2)
    def evaluate(t, mode):
        if mode == "fresh":
            vv, _, nn, *_ = forward(t)
        else:
            def tensor(fn):
                return torch.from_numpy(np.frombuffer(fn(t.tolist()), np.float64).copy().reshape(-1, 3))
            vv = tensor(cap.evaluate_frozen_f64_bytes)
            nn = tensor(cap.evaluate_frozen_normals_f64_bytes)
        return objectives(vv, nn).detach().numpy(), vv.detach().numpy()
    samples = []
    for mode, h in [("fresh", .001), ("fresh", 1e-5), ("frozen", 1e-5), ("frozen", 1e-6)]:
        try:
            fd, fields = [], []
            for delta in h*torch.eye(len(x), dtype=torch.float64):
                plus, vp = evaluate(theta.detach()+delta, mode)
                minus, vm = evaluate(theta.detach()-delta, mode)
                fd.append((plus-minus)/(2*h))
                fields.append((vp-vm)/(2*h))
            fd = np.array(fd).T
            # Exact field on a coaxial frustum with radius (1-t)*a+t*b.
            xyz = v.detach().numpy()
            t = xyz[:, 2]/x[-1]
            radial = xyz.copy()
            radial[:, 2] = 0
            radial /= np.maximum(np.linalg.norm(radial, axis=1), 1e-10)[:, None]
            field = np.zeros_like(fields)
            if cylinder:
                field[0] = radial
            else:
                field[0], field[1] = (1-t[:, None])*radial, t[:, None]*radial
            field[-1, :, 2] = t
            err = abs(jac-fd)
            point_error = np.max(abs(fields-field))
            samples.append(dict(mode=mode, h=h, fd=fd, max_abs=err.max(),
                                point_max=point_error, ok=bool(err.max() < 1e-5 and point_error < 1e-5)))
        except solidgrad.SolidGradError as e:
            samples.append(dict(mode=mode, h=h, ok=False, exception=str(e)))
    ok = len(v) == count+2 and max(abs(jac[0]-expected)) < 1e-8 and all(s["ok"] for s in samples)
    return dict(x=x, cylinder=cylinder, layers=layers, vertices=len(v), values=values.detach().numpy(),
                expected=expected, jac=jac, samples=samples, ok=bool(ok))


def main(output, revolve):
    data = dict(environment=environment(), objectives=["mean radius", "weighted xyz", "weighted normal"],
                seed=316, revolve=revolve, cases=[])
    for x in [[32., 33., 97.], [33., 32., 97.], [7., 4., 15.], [7., 15.]]:
        if revolve and len(x) == 2:
            continue
        for layers in [2, 1, 5]:
            try:
                row = check(x, layers, len(x) == 2, revolve)
            except Exception as e:
                row = dict(x=x, layers=layers, exception=repr(e), ok=False)
            data["cases"].append(row)
            print(x, layers, row["ok"], row.get("exception", ""), flush=True)
            output.write_text(json.dumps(data, default=serialize, allow_nan=False, indent=2)+"\n", encoding="utf8")
    assert all(r["ok"] for r in data["cases"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--revolve", action="store_true")
    args = parser.parse_args()
    main(args.output, args.revolve)

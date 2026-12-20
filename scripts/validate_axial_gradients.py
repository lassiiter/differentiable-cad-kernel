"""Check moving axial rims against fresh captures and a polygonal volume formula."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess

import numpy as np
import torch

import solidgrad._solidgrad
from validate_axial_torus import cases, model


def vectors(data):
    return torch.from_numpy(np.frombuffer(data, np.float64).reshape(-1, 3).copy())


def max_abs(t):
    return t.detach().abs().max().item()


def volume_error(x, theta, v, f, count, height_sign):
    a, b, c = v[f.long()].unbind(1)
    volume = (a * torch.cross(b, c, dim=1)).sum() / 6
    grad, = torch.autograd.grad(volume, theta, retain_graph=True)
    # The meridian polygon is symmetric about R. Its swept volume equals
    # the area times the first-moment factor for a polygonal revolution.
    R, r, h = x[:3]
    h *= height_sign
    alpha = math.acos(-h/r)
    width = math.sqrt((r-h)*(r+h))
    sweep = count * math.sin(2*math.pi/count) * R
    # Refinement can add rows along the tube independent of azimuth.
    # Each ring has exactly count nodes and the annulus adds no vertices.
    assert len(v) % count == 0 and len(f) == 2 * len(v)
    rows = len(v) // count - 1
    assert rows >= count
    mesh = sweep * r*r/2 * (rows * math.sin(2*alpha/rows) - math.sin(2*alpha))
    dh = sweep * r*r * (math.cos(2*alpha/rows) - math.cos(2*alpha)) / width
    expected = theta.new_tensor([mesh/R, (2*mesh-h*dh)/r, height_sign*dh, 0, 0])
    return max_abs(grad - expected), abs(grad[2].item() / (height_sign*4*math.pi*R*width) - 1)


def check(x, reverse):
    return check_program(model(x, reverse), x, 1)


def check_program(p, x, height_sign, steps=(1e-5, 5e-6), volume_check=volume_error):
    """Use -1 for the complement of the portion inside the tool."""
    theta = p.initial_theta(dtype=torch.float64, requires_grad=True)

    def sample(t, count=32):
        v, f, n, _, _, meta = p.forward_with_normals(
            t, circle_segments=count, mesh_dtype=torch.float64, retain_handle=True)
        return v, f, n, meta

    v, f, n, meta = sample(theta)
    handle = meta.handle
    vol32, dh32 = volume_check(x, theta, v, f, 32, height_sign)
    vol64, dh64 = volume_check(x, theta, *sample(theta, 64)[:2], 64, height_sign)
    gen = torch.Generator().manual_seed(8)
    w, k = [torch.randn(u.shape, dtype=u.dtype, generator=gen)/len(u) for u in (v, n)]

    def loss(points, normals):
        return (w*points).sum() + (k*normals).sum()

    grad, = torch.autograd.grad(loss(v, n), theta)
    errors = []
    for step in steps:
        maxima = np.zeros(5)
        for i, d in enumerate(torch.eye(len(theta), dtype=theta.dtype)):
            probes = (theta.detach() + step*d, theta.detach() - step*d)
            (a, fa, b, ma), (c, fc, e, mc) = map(sample, probes)
            if not (ma.signature == meta.signature == mc.signature
                    and torch.equal(f, fa) and torch.equal(f, fc)):
                raise ValueError(f"topology changed at {step=} {i=}")
            dv, dn = (a-c)/(2*step), (b-e)/(2*step)
            av = vectors(handle.forward_velocities_bytes(i, 1e-6))

            def frozen_delta(evaluate):
                plus, minus = (vectors(evaluate(t.tolist())) for t in probes)
                return (plus-minus)/(2*step)

            fv = frozen_delta(handle.evaluate_frozen_f64_bytes)
            fn = frozen_delta(handle.evaluate_frozen_normals_f64_bytes)
            maxima = np.maximum(maxima, [
                max_abs(av-dv), max_abs(fv-dv), max_abs(fn-dn),
                max_abs(grad[i]-loss(dv, dn)), max_abs(grad[i]-loss(fv, fn))])
        errors.append(dict(step=step, velocity=maxima[0], frozen_position=maxima[1],
                           frozen_normal=maxima[2], reverse=maxima[3], reverse_frozen=maxima[4]))
    ok = (max(vol32, vol64) < 1e-6 and dh64 < min(dh32, 0.01)
          and all(v < 1e-6 for row in errors for name, v in row.items() if name != "step"))
    return dict(ok=bool(ok), mesh_grad_abs=[vol32, vol64], dh_rel=[dh32, dh64], errors=errors)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--held-out", action="store_true")
    args = parser.parse_args()
    rows = []
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  held_out=args.held_out, rows=rows)
    for x in cases(args.held_out):
        for reverse in (False, True):
            row = dict(x=x, reverse=reverse, ok=False)
            try:
                row.update(check(x, reverse))
            except Exception as exc:
                row.update(error=repr(exc)[:240])
            rows.append(row)
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(sum(r["ok"] for r in rows), "/", len(rows))
    return all(r["ok"] for r in rows)


if __name__ == "__main__":
    raise SystemExit(int(not main()))

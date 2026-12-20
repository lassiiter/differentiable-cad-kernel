"""Validate a rectangular solid with four editable interior Bézier ordinates."""

import argparse
import hashlib
import importlib.metadata
import json
from pathlib import Path
import random
import resource
import subprocess
import tempfile

import numpy as np
import torch

import solidgrad as dc
import solidgrad._solidgrad
from validate_loft_motion import motion_errors
from validate_spline_exchange import compare


def cases(reserved, seed=317293):
    if reserved:
        rng = random.Random(seed)
        for _ in range(16):
            x, y, h = (rng.uniform(3, 30) for _ in range(3))
            yield [x, y, h, *(h*rng.uniform(-.7, 1.) for _ in range(4)), rng.uniform(-65, 65)]
    else:
        for s in (.25, 1., 10.):
            for d, angle in [([0.]*4, 0.), ([2., -1., 4., -3.], 32.)]:
                yield [*(s*a for a in [12., 10., 8., *d]), angle]


def model(x):
    m = dc.Model()
    names = ["width", "depth", "height", "d11", "d21", "d12", "d22", "angle"]
    a, b, h, *rest = [m.param(n, v) for n, v in zip(names, x, strict=True)]
    block = m.bicubic_block(a, b, h, rest[:4])
    return m.compile(block.rotate(0, rest[4], 0))


def rotation(degrees):
    c, s = np.cos(np.deg2rad(degrees)), np.sin(np.deg2rad(degrees))
    return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])


def roof(x, u, v):
    # Endpoints have zero displacement. Only the middle two basis
    # functions in each direction contribute to the height field.
    def basis(t):
        return np.stack([3*t*(1-t)**2, 3*t*t*(1-t)])

    def slope(t):
        return np.stack([3*(1-t)*(1-3*t), 3*t*(2-3*t)])

    def value(a, b):
        return np.einsum("i...,ji,j...->...", a, np.reshape(x[3:7], (2, 2)), b)

    return (x[2]+value(basis(u), basis(v)), value(slope(u), basis(v))/x[0],
            value(basis(u), slope(v))/x[1])


def volume(x):
    return x[0]*x[1]*(x[2]+sum(x[3:7])/16)


def exchange(p, x, path):
    # Four Gauss points per axis integrate polynomials through degree 7,
    # including the squared height for the z first moment.
    t, w = np.polynomial.legendre.leggauss(4)
    u, v = np.meshgrid((t+1)/2, (t+1)/2)
    z = roof(x, u, v)[0]
    cells = np.outer(w, w)*x[0]*x[1]*z/4
    vol = volume(x)
    assert abs(cells.sum()/vol-1) < 1e-12
    center = (cells*np.array([x[0]*u, x[1]*v, z/2])).sum(axis=(1, 2))/vol
    return compare(p.export_step(x, path), vol, rotation(x[-1]) @ center)


def mesh(x, t, v, f, n, attr):
    faces = f.long()
    edges = torch.cat([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    ids = (edges[:, 0]*len(v)+edges[:, 1]).sort().values
    rev = (edges[:, 1]*len(v)+edges[:, 0]).sort().values
    closed = torch.equal(ids, rev) and bool((ids[1:] != ids[:-1]).all())
    a, b, c = v[faces].unbind(1)
    tri = torch.cross(b-a, c-a, dim=1)
    oriented = bool(((tri[:, None, :]*n[attr.long()]).sum(-1) > 0).all())
    vol = (a*torch.cross(b, c, dim=1)).sum()/6
    g, = torch.autograd.grad(vol, t, retain_graph=True)
    relative = abs(vol.item()/volume(x)-1)
    target = [volume(x)/x[0], volume(x)/x[1], x[0]*x[1], *([x[0]*x[1]/16]*4)]
    grad = np.abs(g.detach().numpy()[:-1]/target-1)

    local = v.detach().numpy() @ rotation(x[-1])
    top = local[:, 2] > .1*x[2]
    z, dx, dy = roof(x, local[top, 0]/x[0], local[top, 1]/x[1])
    pos = float(np.max(np.abs(local[top, 2]-z)))
    normals = np.stack([-dx, -dy, np.ones_like(dx)], axis=1)
    expected = np.zeros_like(local)
    expected[top] = normals/np.linalg.norm(normals, axis=1, keepdims=True)
    mask = top[faces.numpy()].all(axis=1)
    actual = n.detach().numpy()[attr.numpy()[mask]] @ rotation(x[-1])
    normal = float(np.max(np.abs(expected[faces.numpy()[mask]]-actual)))
    return dict(vertices=len(v), triangles=len(f), closed=closed, oriented=oriented,
                volume_rel=relative, dimension_grad_rel=float(max(grad[:3])),
                offset_grad_rel=grad[3:].tolist(), pose_grad_abs=abs(g[-1].item()),
                roof_mm=pos, roof_normal=normal)


def check(row, path):
    x = row["x"]
    p = model(x)
    y = x.copy()
    y[0] *= 1.05
    y[4] += .25*x[2]
    y[5] -= .1*x[2]
    row["step"] = exchange(p, x, path)
    row["edit"] = exchange(p, y, path)
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)

    def sample(u, count=24):
        v, f, n, attr, _, meta = p.forward_with_normals(
            u, circle_segments=count, mesh_dtype=torch.float64, retain_handle=True)
        if meta.census["bspline"] != 1 or meta.census["plane"] != 5:
            raise ValueError(f"unexpected supports {meta.census}")
        if u is t:
            row[str(count)] = mesh(x, t, v, f, n, attr)
        return v, f, n, meta

    base = sample(t)
    sample(t, 48)
    row["differences"] = motion_errors(sample, t, *base)
    coarse, fine = row["24"], row["48"]
    return bool(row["step"]["ok"] and row["edit"]["ok"]
                and all(r["closed"] and r["oriented"] and r["volume_rel"] < .01
                        and r["dimension_grad_rel"] < .01 and r["pose_grad_abs"] < 1e-6
                        and r["roof_mm"] < 1e-8 and r["roof_normal"] < 1e-8 for r in (coarse, fine))
                and all(b < min(a, .01) for a, b in zip(
                    coarse["offset_grad_rel"], fine["offset_grad_rel"], strict=True))
                and all(e < 1e-6 for s in row["differences"] for k, e in s.items() if k != "delta"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--reserved", action="store_true")
    group.add_argument("--confirmation", action="store_true")
    args = parser.parse_args()
    seed = 940271 if args.confirmation else 317293
    reserved = args.reserved or args.confirmation
    rows = []
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  occt=importlib.metadata.version("cadquery-ocp"), reserved=reserved, seed=seed if reserved else None, rows=rows)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        for i, x in enumerate(cases(reserved, seed)):
            row = dict(id=i, x=x, ok=False)
            try:
                row["ok"] = check(row, Path(tmp)/"block.step")
            except Exception as exc:
                row["error"] = repr(exc)[:400]
            rows.append(row)
            report["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(sum(r["ok"] for r in rows), "/", len(rows))
    raise SystemExit(int(not all(r["ok"] for r in rows)))

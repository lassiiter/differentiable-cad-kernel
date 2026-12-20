"""Measure through-cut derivatives against integrated polynomial solids."""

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
from validate_bicubic_block import roof
from validate_loft_motion import motion_errors
from validate_spline_exchange import compare


def cases(reserved, seed=829347):
    if reserved:
        rng = random.Random(seed)
        for _ in range(8):
            yield [rng.uniform(6, 10), *(rng.uniform(-2, 2) for _ in range(4)),
                   rng.uniform(5, 7), rng.uniform(4, 6), rng.uniform(1.3, 2.2),
                   rng.uniform(-55, 55), rng.uniform(-55, 55)]
    else:
        yield [8., 2., 2., 2., 2., 6., 5., 2., 0., 0.]
        yield [9., 1., -.5, 1.8, -1.2, 5.4, 5.7, 1.7, 30., -25.]


def model(x, circle):
    m = dc.Model()
    names = ("h", "a", "b", "c", "d", "cx", "cy", "r", "rx", "rz")
    h, a, b, c, d, u, v, r, rx, rz = [m.param(n, y) for n, y in zip(names, x, strict=True)]
    stock = m.bicubic_block(12, 10, h, [a, b, c, d])
    if circle:
        tool = m.cylinder(r, 30).translate(u, v, -5)
    else:
        tool = m.cube(2*r, 2*r, 30).translate(u-r, v-r, -5)
    return m.compile(stock.difference(tool).rotate(rx, 0, 0).rotate(0, 0, rz))


def moments(x, circle, width=12, depth=10):
    h, a, b, c, d, cx, cy, r, rx, rz = x
    t, w = np.polynomial.legendre.leggauss(8)

    def integrate(u, v, weights):
        z = roof([width, depth, h, a, b, c, d], u/width, v/depth)[0]
        return np.array([np.sum(weights*z*factor) for factor in (1., u, v, z/2)])

    p, q = np.meshgrid(t, t)
    full = integrate(width/2+width/2*p, depth/2+depth/2*q, width*depth/4*np.outer(w, w))
    if circle:
        # z² times the polar Jacobian has radial degree at most 13
        # and angular frequencies through 12.
        radius, angle = np.meshgrid(r*(t+1)/2, np.arange(32)*np.pi/16)
        removed = integrate(cx+radius*np.cos(angle), cy+radius*np.sin(angle),
                            radius*r*w*np.pi/32)
    else:
        removed = integrate(cx+r*p, cy+r*q, r*r*np.outer(w, w))
    vol, *first = full-removed
    sx, sz = np.sin(np.array([rx, rz])*(np.pi/180))
    kx, kz = np.cos(np.array([rx, rz])*(np.pi/180))
    rot = np.array([[kz, -sz, 0], [sz, kz, 0], [0, 0, 1]]) @ np.array(
        [[1, 0, 0], [0, kx, -sx], [0, sx, kx]])
    return vol, rot @ (np.array(first)/vol)


def check(row, path, side="right"):
    x, circle = row["x"], row["circle"]
    p = model(x, circle)
    for key, delta in (("step", 0.), ("edit", .2)):
        y = x.copy()
        y[2] += 2*delta
        y[5 if side in ("left", "right") else 6] += delta if side in ("left", "bottom") else -delta
        y[7] += delta
        row[key] = compare(p.export_step(y, path), *moments(y, circle))
    expected = moments(x, circle)[0]
    # The integral is polynomial in the stock and tool parameters.
    grad = np.array([moments(np.array(x)+1e-20j*e, circle)[0].imag/1e-20
                     for e in np.eye(10)[:8]]+[0., 0.])
    row.update(expected_mm3=expected, expected_grad=grad.tolist())
    scale = np.array([grad[0], *([120/16]*4), 2*x[0]*x[7], 2*x[0]*x[7], abs(grad[7])])
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)

    def sample(u, count=24):
        v, f, n, attr, _, meta = p.forward_with_normals(
            u, circle_segments=count, mesh_dtype=torch.float64, retain_handle=True)
        if u is t:
            a, b, c = v[f.long()].unbind(1)
            tri = torch.cross(b-a, c-a, dim=1)
            volume = (a*tri).sum()/6
            g, = torch.autograd.grad(volume, t, retain_graph=True)
            edges = torch.cat([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]]).long()
            ids = edges[:, 0]*len(v)+edges[:, 1]
            rev = edges[:, 1]*len(v)+edges[:, 0]
            row[str(count)] = dict(
                vertices=len(v), triangles=len(f),
                closed=torch.equal(ids.sort().values, rev.sort().values) and len(ids.unique()) == len(ids),
                disagree=int(((tri[:, None]*n[attr.long()]).sum(-1) <= 0).any(1).sum()),
                mesh_rel=abs(volume.item()/expected-1), gradient=g.tolist(),
                scaled_grad=(np.abs(g.detach().numpy()[:8]-grad[:8])/scale).tolist(),
                pose_abs=g[-2:].abs().max().item())
        return v, f, n, meta

    base = sample(t)
    sample(t, 48)
    row["differences"] = motion_errors(sample, t, *base)
    final = row["48"]
    return bool(row["step"]["ok"] and row["edit"]["ok"]
                and all(row[k]["closed"] and row[k]["disagree"] == 0 for k in ("24", "48"))
                and final["mesh_rel"] < .01 and max(final["scaled_grad"]) < .01
                and final["pose_abs"] < 1e-6
                and all(e < 1e-6 for s in row["differences"] for k, e in s.items() if k != "delta"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--reserved", action="store_true")
    group.add_argument("--confirmation", action="store_true")
    args = parser.parse_args()
    reserved = args.reserved or args.confirmation
    seed = 548217 if args.confirmation else 829347
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  occt=importlib.metadata.version("cadquery-ocp"), reserved=reserved, rows=[])
    if args.confirmation:
        report["seed"] = seed
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        for i, x in enumerate(cases(reserved, seed)):
            for circle in (False, True):
                row = dict(id=i, circle=circle, x=x, ok=False)
                try:
                    row["ok"] = check(row, Path(tmp)/"cut.step")
                except Exception as exc:
                    row["error"] = repr(exc)[:400]
                report["rows"].append(row)
                report["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
                print(i, circle, row["ok"], row.get("error", ""))
    raise SystemExit(int(not all(r["ok"] for r in report["rows"])))

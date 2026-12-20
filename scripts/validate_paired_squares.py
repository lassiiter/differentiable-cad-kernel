"""Validate two separated square through cuts on a polynomial roof."""

import argparse
import hashlib
import importlib.metadata
import json
from pathlib import Path
import random
import resource
import subprocess
import tempfile

import cadquery as cq
import numpy as np
import torch

import solidgrad as dc
import solidgrad._solidgrad
from validate_loft_motion import motion_errors
from validate_roof_cuts import moments
from validate_spline_exchange import compare


SEED = 205831


def cases(reserved, seed=SEED):
    if not reserved:
        for lift in (0., 2.):
            yield [8., *([lift]*4), 3., 5., 1.5, 9., 5., 1.25, 0., 0.]
        yield [7.5, -1., 1.2, .3, -1.8, 2.65, 4.65, 1.1, 9.25, 5.32, 1.4, 24., -37.]
        return
    rng = random.Random(seed)
    for _ in range(16):
        stock = [rng.uniform(6, 10), *(rng.uniform(-2, 2) for _ in range(4))]
        pose = [rng.uniform(-55, 55) for _ in range(2)]
        for u in (3., 9.):
            stock.extend([u+rng.uniform(-.5, .5), 5+rng.uniform(-.5, .5), rng.uniform(1., 1.7)])
        yield [*stock, *pose]


def model(x, reverse=False, shallow=False, *, disk=None):
    m = dc.Model()
    names = "h a b c d x1 y1 r1 x2 y2 r2 rx rz".split()
    p = [m.param(k, v) for k, v in zip(names, x, strict=True)]
    part = m.bicubic_block(12, 10, p[0], p[1:5])
    for i, start in enumerate((8, 5) if reverse else (5, 8)):
        a, b, r = p[start:start+3]
        height = 9 if shallow and i else 30
        if disk == "both" or disk == (start-5)//3:
            tool = m.cylinder(r, height).translate(a, b, -5)
        else:
            tool = m.cube(2*r, 2*r, height).translate(a-r, b-r, -5)
        part = part.difference(tool)
    return m.compile(part.rotate(p[-2], 0, 0).rotate(0, 0, p[-1]))


def reference(x, disk=None):
    # Add the two singly trimmed shapes, subtracting one uncut block.
    def single(xyr, circle=False):
        return moments([*x[:5], *xyr, *x[-2:]], circle)

    (a, u) = single(x[5:8], disk in (0, "both"))
    (b, v) = single(x[8:11], disk in (1, "both"))
    full, center = single([0., 0., 0.])
    volume = a+b-full
    return volume, (a*u+b*v-full*center)/volume


def check(row, path, *, edit=.2, inspect=None):
    x = row["x"]
    disk = row.get("disk")
    p = model(x, row["reverse"], disk=disk)
    return check_openings(row, path, p, lambda y: reference(y, disk),
                          7 if row["reverse"] else 10, edit, inspect)


def check_openings(row, path, p, moments_for_stock, edited_radius, edit, inspect=None):
    x = row["x"]
    radii = range(7, len(x)-2, 3)
    dims = len(x)-2
    for key, delta in (("step", 0.), ("edit", edit)):
        y = x.copy()
        y[edited_radius] += delta
        step = p.export_step(y, path)
        result = compare(step, *moments_for_stock(y))
        row[key] = result
        shape = cq.importers.importStep(str(step)).val()
        result["inner_loops"] = sorted(len(f.innerWires()) for f in shape.Faces() if f.innerWires())
        result["ok"] = result["ok"] and result["inner_loops"] == [len(radii)]*2

    expected = moments_for_stock(x)[0]
    grad = np.array([moments_for_stock(x+1e-20j*e)[0].imag/1e-20 for e in np.eye(len(x))[:dims]])
    scale = np.array([grad[0], *([120/16]*4),
                      *[s for i in radii for s in (2*x[0]*x[i], 2*x[0]*x[i], abs(grad[i]))]])
    row.update(expected_mm3=expected, expected_gradient=grad.tolist())
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    attrs = {}

    def sample(u, count=24):
        v, f, n, attr, _, meta = p.forward_with_normals(
            u, circle_segments=count, mesh_dtype=torch.float64, retain_handle=True)
        if inspect is not None:
            inspect(u, count, v, f, n, attr, meta)
        if u is t:
            attrs[count] = attr
            a, b, c = v[f.long()].unbind(1)
            tri = torch.cross(b-a, c-a, dim=1)
            volume = (a*tri).sum()/6
            g, = torch.autograd.grad(volume, t, retain_graph=True)
            edges = torch.cat([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]]).long()
            ids = edges[:, 0]*len(v)+edges[:, 1]
            rev = edges[:, 1]*len(v)+edges[:, 0]
            row[str(count)] = dict(
                vertices=len(v), triangles=len(f), census=meta.census,
                closed=torch.equal(ids.sort().values, rev.sort().values) and len(ids.unique()) == len(ids),
                min_corner_dot=float((tri[:, None]*n[attr.long()]).sum(-1).min().detach()),
                mesh_rel=abs(volume.item()/expected-1), gradient=g.tolist(),
                scaled_grad=(np.abs(g.detach().numpy()[:dims]-grad)/scale).tolist(),
                pose_abs=g[-2:].abs().max().item())
        elif not torch.equal(attr, attrs[count]):
            raise ValueError("split normal indices changed during a smooth edit")
        return v, f, n, meta

    base = sample(t)
    sample(t, 48)
    row["differences"] = motion_errors(sample, t, *base)
    final = row["48"]
    return bool(row["step"]["ok"] and row["edit"]["ok"]
                and all(row[k]["closed"] and row[k]["min_corner_dot"] > 0 for k in ("24", "48"))
                and final["mesh_rel"] < .01 and max(final["scaled_grad"]) < .01
                and final["pose_abs"] < 1e-6
                and all(e < 1e-6 for s in row["differences"] for k, e in s.items() if k != "delta"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--reserved", action="store_true")
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  occt=importlib.metadata.version("cadquery-ocp"), seed=SEED if args.reserved else None, rows=[])
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        for i, x in enumerate(cases(args.reserved)):
            for reverse in (False, True):
                row = dict(id=i, reverse=reverse, x=x, ok=False)
                try:
                    row["ok"] = check(row, Path(tmp)/"pair.step")
                except Exception as exc:
                    row["error"] = repr(exc)[:500]
                report["rows"].append(row)
                report["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
                print(i, reverse, row["ok"], row.get("error", ""), flush=True)
    raise SystemExit(int(not all(r["ok"] for r in report["rows"])))

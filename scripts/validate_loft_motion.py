"""Compare loft velocities and adjoints with analytical volume and independent rebuilds."""

import argparse
import hashlib
import importlib.metadata
import json
from pathlib import Path
import random
import subprocess
import tempfile

import cadquery as cq
import numpy as np
import torch

import solidgrad as dc
import solidgrad._solidgrad
from validate_axial_gradients import max_abs, vectors

BASE = [(-3., -2.), (3., -2.), (3., 2.), (-3., 2.)]


def cases(reserved):
    rng = random.Random(519034)
    for i in range(24 if reserved else 8):
        if reserved:
            r, k, h = rng.uniform(.4, 2.5), rng.uniform(.15, 1.5), rng.uniform(4, 20)
            rest = [rng.uniform(-s, s) for s in (4, 4, 65, 65)]
        else:
            r, k, h = 1.6, .35, 10.
            rest = [2., -1., 35., -25.]
        yield [(-1)**i*r, (-1)**(i//2)*k, (-1)**(i//4)*h, *rest], bool(i % 3 == 1)


def program(params, clockwise):
    m = dc.Model()
    r, k, h, dx, dy, ax, ay = [m.param(n, v) for n, v in zip(
        ("scale", "twist", "height", "dx", "dy", "ax", "ay"), params, strict=True)]
    base = BASE[::-1] if clockwise else BASE
    upper = [(r*x-k*y, r*y+k*x) for x, y in base]
    solid = m.loft([dict(points=base), dict(points=upper, origin=(dx, dy, h))])
    return m.compile(solid.rotate(ax, 0, 0).rotate(0, ay, 0))


def reference(params):
    r, k, h = params[:3]
    area = 8*(1+r+r*r+k*k)
    return area*abs(h), [8*abs(h)*(1+2*r), 16*abs(h)*k, np.sign(h)*area, 0, 0, 0, 0]


def exchange(p, params, path):
    edited = list(params)
    edited[0] *= .91
    edited[2] *= 1.08
    r, k, h, dx, dy, ax, ay = edited
    sx, sy = np.sin(np.deg2rad([ax, ay]))
    cx, cy = np.cos(np.deg2rad([ax, ay]))
    rot = np.array([[cy, 0, sy], [0, 1, 0], [-sy, 0, cy]]) @ np.array(
        [[1, 0, 0], [0, cx, -sx], [0, sx, cx]])
    # Each coordinate is bilinear on each patch, so its extrema are at corners.
    corners = np.array([(x, y, 0) for x, y in BASE] +
                       [(r*x-k*y+dx, r*y+k*x+dy, h) for x, y in BASE]) @ rot.T
    expected = np.r_[corners.min(0), corners.max(0)]
    shape = cq.importers.importStep(str(p.export_step(edited, path))).val()
    from OCP.Bnd import Bnd_Box
    from OCP.BRepBndLib import BRepBndLib
    box = Bnd_Box()
    BRepBndLib.AddOptimal_s(shape.wrapped, box, False, False)
    return dict(valid=shape.isValid(), solids=len(shape.Solids()),
                volume_rel=abs(shape.Volume(1e-9)/reference(edited)[0]-1),
                bounds_mm=float(np.max(np.abs(np.array(box.Get())-expected))))


def motion_errors(sample, t, v, f, n, meta, *, probe_h=1e-6):
    """Compare velocity and both pullbacks with fresh and frozen probes."""
    handle = meta.handle
    rng = torch.Generator().manual_seed(217)
    w, z = [torch.randn(u.shape, dtype=u.dtype, generator=rng)/len(u) for u in (v, n)]
    gv, = torch.autograd.grad((v*w).sum(), t, retain_graph=True)
    gn, = torch.autograd.grad((n*z).sum(), t)
    differences = []
    for delta in (1e-5, 5e-6):
        errors = np.zeros(7)
        for i, d in enumerate(torch.eye(len(t), dtype=t.dtype)):
            probes = t.detach()+delta*d, t.detach()-delta*d
            (a, fa, b, ma), (c, fc, e, mc) = map(sample, probes)
            if not (ma.signature == meta.signature == mc.signature
                    and torch.equal(f, fa) and torch.equal(f, fc)):
                raise ValueError(f"topology changed at {delta=} {i=}")
            dv, dn = (a-c)/(2*delta), (b-e)/(2*delta)
            velocity = vectors(handle.forward_velocities_bytes(i, probe_h))

            def frozen(fn):
                plus, minus = (vectors(fn(u.tolist())) for u in probes)
                return (plus-minus)/(2*delta)

            fv = frozen(handle.evaluate_frozen_f64_bytes)
            fn = frozen(handle.evaluate_frozen_normals_f64_bytes)
            errors = np.maximum(errors, [
                max_abs(velocity-dv), max_abs(fv-dv), max_abs(fn-dn),
                max_abs(gv[i]-(w*dv).sum()), max_abs(gn[i]-(z*dn).sum()),
                max_abs(gv[i]-(w*fv).sum()), max_abs(gn[i]-(z*fn).sum())])
        differences.append(dict(delta=delta, velocity=errors[0], frozen_position=errors[1],
                                       frozen_normal=errors[2], reverse_position=errors[3],
                                       reverse_normal=errors[4], reverse_frozen_position=errors[5],
                                       reverse_frozen_normal=errors[6]))
    return differences


def check(row, path):
    x = row["x"]
    p = program(x, row["clockwise"])
    step = row["edited_step"] = exchange(p, x, path)
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)

    def sample(u, probe=1e-6):
        v, f, n, _, _, meta = p.forward_with_normals(
            u, circle_segments=32, mesh_dtype=torch.float64, retain_handle=True, probe_h=probe)
        return v, f, n, meta

    expected, target = reference(x)
    row["volume"] = []
    for probe in (1e-4, 1e-8, 1e-6):
        v, f, n, meta = sample(t, probe)
        a, b, c = v[f.long()].unbind(1)
        vol = (a*torch.cross(b, c, dim=1)).sum()/6
        g, = torch.autograd.grad(vol, t, retain_graph=True)
        row["volume"].append(dict(probe=probe, value_abs=abs(vol.item()-expected),
                                  grad_abs=max_abs(g-t.new_tensor(target))))

    row["differences"] = motion_errors(sample, t, v, f, n, meta)
    return bool(step["valid"] and step["solids"] == 1 and step["volume_rel"] < 1e-6
                and step["bounds_mm"] < 1e-6
                and all(max(s["value_abs"], s["grad_abs"]) < 1e-6 for s in row["volume"])
                and all(v < 1e-6 for s in row["differences"] for k, v in s.items() if k != "delta"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--reserved", action="store_true")
    args = parser.parse_args()
    rows = []
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  occt=importlib.metadata.version("cadquery-ocp"), reserved=args.reserved, rows=rows)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        for i, (x, clockwise) in enumerate(cases(args.reserved)):
            row = dict(id=i, x=x, clockwise=clockwise, ok=False)
            try:
                row["ok"] = check(row, Path(tmp)/"edited.step")
            except Exception as exc:
                row["error"] = repr(exc)[:300]
            rows.append(row)
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(sum(r["ok"] for r in rows), "/", len(rows))
    raise SystemExit(int(not all(r["ok"] for r in rows)))

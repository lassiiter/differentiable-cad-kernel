"""Composed pose and shape parameters. Compare OCCT, fresh and captured meshes."""
import argparse
import json
import math
from pathlib import Path
from time import perf_counter

import cadquery as cq
import solidgrad
import numpy as np
import torch

from geometry import central
from loft import rings, reference as shoulder
from models import LABELS, SCRATCH, UNITS, environment, exact, moments, serialize
from operations import LIMITS, attempt, build, mesh_check, step_check

SIZES = dict(Cylinder=4., Cone=4., Torus=2., Sphere=5., Loft=5., SweepHelix=1.,
             LoftStretch=5., SweepHelixStretch=1.)
NAMES = ["radius", "shift", "angle", "scale", "tilt"]
DIRECTION = np.array([.37, -.83, .41])
DIRECTION /= np.linalg.norm(DIRECTION)


def shape(case, x, m=None):
    r, shift, angle, scale, tilt = x
    kind = case.removesuffix("Stretch")
    if kind == "Loft":
        dims = [12., r, .63]
        if m:
            t = np.arange(8)*math.pi/4
            base = m.loft([dict(origin=(0, 0, z), points=[
                (a*float(np.cos(u)), b*float(np.sin(u))) for u in t]) for a, b, z in rings(dims)])
        else:
            base = shoulder(dims, 8)[0]
    else:
        base = build(kind, r, m)
    offset = (shift, -2, 1.3)
    axis = (1., -2., 3.)
    pivot = (.3, -.7, .2)
    normal = (1., tilt, -.36)
    plane = (1.2, -1.7, 2.)
    stretch = kind != case
    if m:
        factors = (scale, .91, 1.15) if stretch else (scale,)*3
        return (base.scale(*factors).translate(*offset).rotate(13., angle, -17.)
                .rotate_axis(axis, angle, origin=pivot).mirror(plane, normal))
    if stretch:
        base = base.transformGeometry(cq.Matrix([[scale, 0., 0., 0.], [0., .91, 0., 0.],
                                                 [0., 0., 1.15, 0.]]))
    else:
        base = base.scale(scale)
    body = base.translate(offset)
    for vec, a in [((0, 0, 1), -17.), ((0, 1, 0), angle), ((1, 0, 0), 13.)]:
        body = body.rotate((0, 0, 0), vec, a)
    body = body.rotate(pivot, tuple(np.add(axis, pivot)), angle).mirror(normal, plane)
    if not body.isValid() or len(body.Solids()) != 1:
        raise ValueError("Invalid OCCT reference")
    return body


def measure(v, f, n):
    direction = torch.tensor(DIRECTION)
    return torch.cat((moments(v, f), (n @ direction).square().mean().reshape(1)))


def gradients(p, x, segments):
    params = torch.tensor(x, dtype=torch.float64, requires_grad=True)

    def fresh(z):
        return p.forward_with_normals(z, circle_segments=segments, height_segments=2,
                                      mesh_dtype=torch.float64, retain_handle=True)
    v, f, n, af, _, meta = fresh(params)
    obs = measure(v, f, n)
    a, b, c = v.detach()[f.long()].unbind(1)
    normals = torch.linalg.cross(b-a, c-a)
    alignment = (normals/normals.norm(dim=1, keepdim=True)*n.detach()[af.long()].mean(1)).sum(1)
    row = dict(census=meta.census, values=obs.detach().numpy(), vertices=len(v), normals=len(n),
               min_alignment=alignment.min().item(), unit_error=abs(n.detach().norm(dim=1)-1).max().item())
    try:
        jac = np.stack([torch.autograd.grad(y, params, retain_graph=True)[0].numpy() for y in obs])
        row.update(jac=jac)
    except Exception as exc:
        row.update(error=repr(exc), ok=False)
        return row
    row.update(checks=[], ok=bool(row["min_alignment"] > 0 and row["unit_error"] < 1e-9))
    for mode, steps in [("fresh", [1e-4, 1e-5]), ("frozen", [5e-6, 1e-6])]:
        def evaluate(z):
            if mode == "fresh":
                vv, ff, nn = fresh(torch.from_numpy(z))[:3]
            else:
                vv, nn = [torch.from_numpy(np.frombuffer(fn(z.tolist()), np.float64).copy().reshape(-1, 3))
                          for fn in (meta.handle.evaluate_frozen_f64_bytes,
                                     meta.handle.evaluate_frozen_normals_f64_bytes)]
                ff = f
            return measure(vv, ff, nn).numpy()
        for h in steps:
            check = dict(mode=mode, h=h)
            try:
                fd = central(evaluate, x, h)
                ratio = abs(fd-jac)/(np.r_[UNITS, 1.][:, None]*1e-7 + abs(fd)*1e-5)
                check.update(fd=fd, max_ratio=ratio.max(), failures=np.argwhere(ratio > 1),
                             ok=bool((ratio <= 1).all()))
            except Exception as exc:
                check.update(exception=repr(exc), ok=False)
            row["checks"].append(check)
            row["ok"] &= check["ok"]
    return row


def trial(case, segments):
    x = np.array([SIZES[case], 3.5, 24., 1.1, .42])
    m = solidgrad.Model()
    p = m.compile(shape(case, [m.param(k, v) for k, v in zip(NAMES, x)], m))
    ref = shape(case, x)
    row = dict(x=x, reference=exact(ref))
    row["step"] = attempt(lambda: step_check(p, x, SCRATCH/f"pose_{case}.step", ref))
    row["mesh"] = attempt(lambda: mesh_check(p, x, ref))
    row["grad"] = attempt(lambda: gradients(p, x, segments))
    row["ok"] = all(row[k]["ok"] for k in ("step", "mesh", "grad"))
    return row


def main(output, cases, segments):
    SCRATCH.mkdir(exist_ok=True, parents=True)
    data = dict(environment=environment(), parameters=NAMES, units=np.r_[UNITS, 1.],
                observables=LABELS+["normal_projection"], direction=DIRECTION, limits=LIMITS,
                segments=segments, mesh_segments=128, cases={})
    for case in cases or SIZES:
        begin = perf_counter()
        row = attempt(lambda: trial(case, segments))
        row["seconds"] = perf_counter()-begin
        data["cases"][case] = row
        print(case, [k for k in ("step", "mesh", "grad") if not row.get(k, {}).get("ok")],
              row.get("exception", ""), row.get("grad", {}).get("error", ""), flush=True)
        output.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n",
                          encoding="utf8")
    return int(any(not r["ok"] for r in data["cases"].values()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("cases", nargs="*")
    parser.add_argument("--segments", type=int, default=32)
    args = parser.parse_args()
    raise SystemExit(main(args.output, args.cases, args.segments))

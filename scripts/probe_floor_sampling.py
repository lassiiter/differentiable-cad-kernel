"""Stress the shallow sampling rule at the switch and on other sizes."""

import argparse
from itertools import product
import json
import math
import random
from pathlib import Path

import torch

import solidgrad as dc
from probe_blind_limits import depth_limit
from probe_cross_drill_motion import valid, vectors
from probe_floor_slopes import header, measure, model, sample, volume


def sizes():
    for big, r, y in product((4., 5., 6., 7.), (1., 1.25, 1.5, 1.75), (0., .35)):
        floor = -depth_limit(y, 0., big, r)+.001
        yield [big, r, y, 8., 19., 13., -2., 0., floor, 10.]


SEED = 479105


def varied():
    draw = random.Random(SEED).uniform
    for i in range(64):
        big, r = draw(4., 7.), draw(1., 1.8)
        y = draw(0., .5) if i % 2 else 0.
        floor = -depth_limit(y, 0., big, r)+.001
        yield [big, r, y, 8., draw(10., 65.), 13., -2., 0., floor, 10.]


def switches():
    for y, tilt, sign, reverse in product((0., .35), (0., 15.), (1, -1), (False, True)):
        floor = (.75-math.sqrt(25.-y*y))/math.cos(math.radians(tilt))
        yield [5., 1.5, y, 8., 19., 13., -2., tilt, floor, 10.], sign, reverse


def transition(row):
    p = model(row["x"], row["sign"], row["reverse"], fixed=row.get("fixed", False))
    t = p.initial_theta(dtype=torch.float64)

    def capture(side):
        u = t.detach().clone()
        u[row.get("parameter", 8)] += side*row.get("h", 1e-6)
        u.requires_grad_()
        v, f, n, a, _, meta = p.forward_with_normals(
            u, circle_segments=48, height_segments=1, mesh_dtype=t.dtype, retain_handle=True)
        mesh = measure(v.detach(), f, n.detach(), a)
        grad, = torch.autograd.grad(volume(v, f), u)
        return u, meta, f, a, dict(side=side, vertices=len(v), mesh=mesh, valid=valid(mesh),
                                   floor_rate=float(grad[8]))

    pair = [capture(side) for side in (-1, 1)]
    row["ends"] = [end[-1] for end in pair]
    row["signature"] = pair[0][1].signature == pair[1][1].signature
    row["layout"] = pair[0][1].handle.same_mesh_layout(pair[1][1].handle)
    row["replay"] = []
    for (u, _, _, _, _), (_, meta, f, a, _) in zip(pair, reversed(pair)):
        result = {}
        row["replay"].append(result)
        for name, evaluate in (("positions", meta.handle.evaluate_frozen_f64_bytes),
                               ("normals", meta.handle.evaluate_frozen_normals_f64_bytes)):
            try:
                result[name] = dict(size=len(evaluate(u.tolist())))
            except dc.SolidGradError as exc:
                result[name] = dict(kind=type(exc).__name__, refusal=str(exc)[:300])
        if all("size" in record for record in result.values()):
            v = vectors(meta.handle.evaluate_frozen_f64_bytes(u.tolist()))
            n = vectors(meta.handle.evaluate_frozen_normals_f64_bytes(u.tolist()))
            result["valid"] = valid(measure(v, f, n, a))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--grid-only", action="store_true", help="reproduce the initial size grid")
    parser.add_argument("--fixed", action="store_true")
    args = parser.parse_args()
    data = dict(**header(), seed=SEED, sizes=[], switches=[])
    for x in sizes() if args.grid_only else (*sizes(), *varied()):
        row = dict(x=x, sign=1, reverse=False, ok=False, fixed=args.fixed)
        try:
            sample(row)
        except Exception as exc:
            row["error"] = repr(exc)[:300]
        data["sizes"].append(row)
    for x, sign, reverse in switches():
        row = dict(x=x, sign=sign, reverse=reverse)
        row["fixed"] = args.fixed
        try:
            transition(row)
        except Exception as exc:
            row["error"] = repr(exc)[:300]
        data["switches"].append(row)
    args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")

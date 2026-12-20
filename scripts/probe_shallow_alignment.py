"""Bracket the stock partition and the sampling switches on a blind cut."""

import argparse
from itertools import product
import json
import math
from pathlib import Path
import tempfile

import torch

from probe_floor_sampling import header, measure, model, switches, transition, valid
from validate_blind_motion import MIX, inspect_step, target, volume
from validate_shallow_motion import cohort


def configurations():
    base = list(cohort())[7][0]
    for i, h in enumerate((0., 1e-5, 3e-5, 5e-5, 8e-5, 9e-5, 1e-4, 1.1e-4, 1.2e-4, 1.4e-4, 2e-4)):
        yield "mixed", i, [v+h*dv for v, dv in zip(base, MIX, strict=True)]
    # Seat an opening extremum next to an existing stock sample.
    # For an even stock count the same separation works at both entrances.
    big, r = base[:2]
    n = math.ceil(math.pi/math.acos(1.-.001/big))
    pitch = math.tau/n/6
    for i, gap in enumerate((2., 4., 4.5, 5., 7.5, 9.9, 10., 10.1, 11., 20.)):
        y = big*math.sin(33*pitch-gap*1e-6)-r
        yield "angle", i, [big, r, y, 8., 19., 13., -2., 0., -6.54, 10.]


def boundaries():
    for x, sign, reverse in switches():
        for h in (1e-6, 5e-6):
            yield dict(x=x, sign=sign, reverse=reverse, h=h, parameter=8)
    # One original cap chord enters the lateral selection when the
    # offset reaches this value. Keep both poses well inside containment.
    pitch = math.tau/math.ceil(math.pi/math.acos(1.-.001/5.))
    for index, sign, reverse, h in product((10, 11), (1, -1), (False, True), (1e-6, 5e-6)):
        y = 5.*math.sin((index+.5)*pitch)*math.cos(pitch/2)-1.5-10.*pitch
        x = [5., 1.5, y, 8., 19., 13., -2., 0., -4.4, 10.]
        yield dict(x=x, sign=sign, reverse=reverse, h=h, parameter=2)


def capture(row, path):
    x, sign = row["x"], row["sign"]
    p = model(x, sign, row["reverse"], fixed=row.get("fixed", False))
    t = p.initial_theta(dtype=torch.float64)
    ref = row["target"] = target(x)
    v, f, n, a, _, meta = p.forward_with_normals(
        t, circle_segments=48, height_segments=1, mesh_dtype=t.dtype, retain_handle=True)
    mesh = row["mesh"] = measure(v.detach(), f, n.detach(), a)
    row["valid"] = valid(mesh)
    rate, = torch.autograd.grad(volume(v, f), t)
    row["radius"] = float(rate[1])
    row["slope_error"] = abs(row["radius"]/ref["radius"]-1.)
    row["step"] = inspect_step(meta.handle.export_step_bytes(), path, x, sign, False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--fixed", action="store_true")
    args = parser.parse_args()
    data = dict(**header(), rows=[], boundaries=[])
    with tempfile.TemporaryDirectory() as work:
        for (kind, i, x), sign, reverse in product(configurations(), (1, -1), (False, True)):
            row = dict(kind=kind, id=i, x=x, sign=sign, reverse=reverse, fixed=args.fixed)
            try:
                capture(row, Path(work)/"opening.step")
            except Exception as exc:
                row["error"] = repr(exc)[:300]
                print(kind, i, sign, reverse, row["error"], flush=True)
            data["rows"].append(row)
    for row in boundaries():
        row["fixed"] = args.fixed
        try:
            transition(row)
        except Exception as exc:
            row["error"] = repr(exc)[:300]
        data["boundaries"].append(row)
    args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")

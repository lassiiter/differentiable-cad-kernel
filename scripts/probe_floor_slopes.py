"""Measure the local volume and mesh gates near both ends of a blind hole."""

import argparse
import json
from pathlib import Path

import torch

from probe_blind_limits import cases
from probe_cross_drill_motion import valid
from validate_blind_motion import NAMES, header, measure, model, target, volume


def inputs():
    for state in cases():
        if state["margin"] > 0.:
            yield [5., 1.5, state["y"], 8., 19., 13., -2., state["tilt"], state["floor"], 10.], state["sign"]


def sample(row):
    x, sign, reverse = row["x"], row["sign"], row["reverse"]
    p = model(x, sign, reverse, fixed=row.get("fixed", False))
    t = p.initial_theta(dtype=torch.float64)
    ref = row["target"] = target(x)
    v, f, m, a, _, meta = p.forward_with_normals(
        t, circle_segments=48, height_segments=1, mesh_dtype=t.dtype, retain_handle=True)
    mesh = row["mesh"] = measure(v.detach(), f, m.detach(), a)
    row["valid"] = valid(mesh)
    row["seeding"] = meta.handle.analytical_seeding_stats()
    grad, = torch.autograd.grad(volume(v, f), t)
    rates = row["rates"] = dict(zip(NAMES, grad.tolist(), strict=True))
    errors = row["relative"] = {k: abs(rates[k]/ref[k]-1.) for k in ("radius", "floor", "tilt") if ref[k]}
    row["ok"] = row["valid"] and max(errors.values()) < .01 and (x[7] != 0. or abs(rates["tilt"]) < 1e-4)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    for i, (x, sign) in enumerate(inputs()):
        for reverse in (False, True):
            row = dict(id=i, x=x, sign=sign, reverse=reverse, ok=False)
            try:
                sample(row)
            except Exception as exc:
                row["error"] = repr(exc)[:350]
            data["rows"].append(row)
            if not row["ok"]:
                print(i, reverse, row.get("valid"), row.get("relative"), row.get("error", ""), flush=True)
        args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")

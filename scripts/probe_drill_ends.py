"""Bracket each end of the finite drill path independently, including contact."""

import argparse
from itertools import product
import json
from pathlib import Path
import tempfile

import cadquery as cq
import torch

import solidgrad as dc
from probe_cross_drill_motion import analytical, valid
from validate_finite_drill import header, margins, measure, model, reaches, step, target


def cases():
    gaps = (.05, .01, .001, .0001, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10)
    for sign, k in product((1, -1), range(4)):
        y, angle = 2.5*sign, 30.*sign
        dz, dt = reaches(5., 1.5, y, angle)
        for gap in (*gaps, 0., *(-h for h in reversed(gaps))):
            z = (dz+gap, 16.-dz-gap, 8., 8.)[k]
            x = [5., 1.5, y, z, 19., 13., -2., angle,
                 dt+gap if k == 2 else 10., dt+gap if k == 3 else 10.]
            yield dict(x=x, sign=sign, end=k, gap=gap)


def run(row, path):
    x = row["x"]
    row["margins"] = margins(x)
    p = model(x, row["sign"], False)
    t = p.initial_theta(dtype=torch.float64)
    try:
        v, f, m, a, _, meta = p.forward_with_normals(
            t, circle_segments=48, height_segments=1, mesh_dtype=t.dtype, retain_handle=True)
    except dc.SolidGradError as exc:
        row["refusal"] = str(exc)[:300]
        return
    mesh = row["mesh"] = measure(v.detach(), f, m.detach(), a)
    row["seeding"] = meta.handle.analytical_seeding_stats()
    if row["gap"] <= 0.:
        row["unexpected"] = True
        return
    row["mesh_ok"] = (valid(mesh) and analytical(row["seeding"])
                      and abs(mesh["signed_mm3"]/target(x)["volume"]-1.) < .01)
    try:
        row["step"] = step(meta.handle.export_step_bytes(), path, x, False)
    except Exception as exc:
        row["step"] = dict(ok=False, error=repr(exc)[:300])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as work:
        for row in cases():
            try:
                run(row, Path(work)/"edge.step")
            except Exception as exc:
                row["error"] = repr(exc)[:300]
            data["rows"].append(row)
            if len(data["rows"]) % 7 == 0:
                args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
            print(row["sign"], row["end"], row["gap"], row.get("mesh_ok"), row.get("step", {}).get("ok"),
                  row.get("refusal", row.get("error", ""))[:120], flush=True)

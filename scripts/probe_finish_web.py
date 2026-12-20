"""Probe both sides of contact with a neighboring through hole."""

import argparse
import json
from pathlib import Path
import tempfile

import cadquery as cq
import torch

import solidgrad as dc
from probe_bore_orders import cases, expected, header, measure, model, profile, valid, volume

GAPS = (-.1, -1e-6, 0., 5e-10, 5e-9, 1e-7, 1e-5, .001, .01)


def run(row, path):
    spec = row["spec"]
    p = model(spec)
    t = p.initial_theta(dtype=torch.float64)
    if row["gap"] > 0.:
        _, target, slopes = expected(spec)
        row.update(target=target, expected=slopes)
    try:
        p.export_step(t, path)
        step = cq.importers.importStep(str(path)).val()
        row["step"] = profile(step, spec, row["target"]) if "target" in row else {"valid": step.isValid()}
    except dc.SolidGradError as exc:
        row["step"] = dict(refusal=str(exc)[:400])
    except Exception as exc:
        row["step"] = dict(error=repr(exc)[:400])
    try:
        v, f, n, a, _, meta = p.forward_with_normals(t, circle_segments=48, mesh_dtype=t.dtype,
                                                    retain_handle=True)
        mesh = measure(v.detach(), f, n.detach(), a)
        row.update(mesh=mesh, valid=valid(mesh), seeding=meta.handle.analytical_seeding_stats())
        grad, = torch.autograd.grad(volume(v, f), t)
        row["rates"] = grad.tolist()
    except dc.SolidGradError as exc:
        row["refusal"] = str(exc)[:400]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for spec in cases(False):
            for gap in GAPS:
                row = dict(spec=dict(spec, second=[12.+gap, 7.]), gap=gap)
                try:
                    run(row, Path(tmp)/"web.step")
                except Exception as exc:
                    row["error"] = repr(exc)[:400]
                data["rows"].append(row)
            print(spec["order"], spec["treatment"], spec["rounded"], flush=True)
            args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")

"""Check for cracks where the bore and transition surface share samples."""

import argparse
import json
from pathlib import Path

import torch

from probe_bore_rims import cases, header, measure, model, valid

DENSITIES = (12, 24, 32, 48, 64, 96, 128, 256)


def run():
    for i in (1, 3, 6, 8):
        p = model(list(cases())[i])
        for n in DENSITIES:
            row = dict(case=i, n=n)
            try:
                x = p.initial_theta(dtype=torch.float64)
                v, f, k, a, _, _ = p.forward_with_normals(
                    x, circle_segments=n, mesh_dtype=x.dtype, retain_handle=True)
                mesh = measure(v.detach(), f, k.detach(), a)
                row.update(mesh=mesh, valid=valid(mesh))
            except Exception as exc:
                row["error"] = str(exc)[:300]
            yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), rows=list(run()))
    args.output.write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")
    print([r for r in data["rows"] if not r.get("valid")])

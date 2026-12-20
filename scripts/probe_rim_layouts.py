"""Probe nearby changes in triangle choices on extra development stocks."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import torch

import solidgrad._solidgrad
from validate_bore_correspondence import layouts
from validate_paired_squares import model


def run(output, seed=74109):
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  seed=seed, rows=[])
    for i, x in enumerate(layouts(True, seed)):
        reverse = bool(i % 2)
        p = model(x, reverse=reverse, disk="both")
        t = p.initial_theta(dtype=torch.float64, requires_grad=False)

        def sample(y):
            _, f, _, a, _, info = p.forward_with_normals(
                y, circle_segments=24, mesh_dtype=t.dtype, retain_handle=True)
            return f, a, info.signature

        f, a, sig = sample(t)
        row = dict(id=i, x=x, reverse=reverse, passed=0, failures=[])
        for param, e in enumerate(torch.eye(len(t), dtype=t.dtype)):
            for delta in (-1e-5, 1e-5):
                try:
                    g, b, other = sample(t+delta*e)
                    if sig == other and torch.equal(f, g) and torch.equal(a, b):
                        row["passed"] += 1
                    else:
                        count = int((f != g).any(dim=1).sum()) if f.shape == g.shape else None
                        row["failures"].append(dict(param=param, delta=delta, changed_triangles=count))
                except Exception as exc:
                    row["failures"].append(dict(param=param, delta=delta, error=repr(exc)[:400]))
        report["rows"].append(row)
        print(i, row["passed"], row["failures"], flush=True)
        output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--seed", type=int, choices=(74109, 516293, 934817), default=74109)
    args = parser.parse_args()
    run(args.output, args.seed)

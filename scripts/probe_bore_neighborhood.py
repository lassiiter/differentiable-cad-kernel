"""Sweep the two former failure neighborhoods, with replay in both directions."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess

import torch

import solidgrad._solidgrad
from validate_bore_correspondence import layouts
from validate_opening_replay import measure, replay, valid
from validate_paired_squares import model


def sweep(x, reverse):
    p = model(x, reverse=reverse, disk="both")
    initial = p.initial_theta(dtype=torch.float64, requires_grad=False)
    previous = None
    for step in range(-16, 17):
        t = initial.clone()
        t[7] += step*1e-5
        row = dict(step=step, gap_mm=math.dist(x[5:7], x[8:10])-float(t[7])-x[10])
        try:
            mesh = p.forward_with_normals(t, circle_segments=24, mesh_dtype=t.dtype, retain_handle=True)
            row["fresh"] = measure(*mesh[:4])
            if previous is not None:
                a, u = previous
                row["forward"] = replay(a, mesh, t, "control")
                row["reverse"] = replay(mesh, a, u, "control")
            previous = mesh, t
        except Exception as exc:
            row["error"] = repr(exc)[:400]
            previous = None
        yield row


def run(output, kernel):
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    report = dict(revision=revision, kernel_revision=kernel or revision,
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=[])
    for seed in (516293, 74109):
        x = list(layouts(True, seed))[10]
        for reverse in (False, True):
            samples = list(sweep(x, reverse))
            report["rows"].append(dict(seed=seed, id=10, x=x, reverse=reverse, samples=samples))
            output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
            directions = [s[k] for s in samples for k in ("forward", "reverse") if k in s]
            print(seed, reverse, "valid", sum("fresh" in s and valid(s["fresh"]) for s in samples),
                  "aligned", sum(r["ok"] and r["same_signature"] for r in directions),
                  "invalid returned", sum("mesh" in r and not valid(r["mesh"]) for r in directions),
                  "refusals", sum("errors" in r for r in directions), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--kernel-revision", help="source of a separately loaded extension")
    args = parser.parse_args()
    run(args.output, args.kernel_revision)

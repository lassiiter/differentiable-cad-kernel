"""Check derivatives in a narrow gap without editing a bore into its neighbor."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import torch

import solidgrad._solidgrad
from validate_diagonal_bores import pair
from validate_loft_motion import motion_errors
from validate_opening_replay import measure, valid
from validate_paired_squares import model


def evaluate(row):
    p = model(row["x"], row["reverse"], disk="both")
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    attrs = None

    def sample(u):
        nonlocal attrs
        v, f, n, a, _, meta = p.forward_with_normals(
            u, circle_segments=24, mesh_dtype=t.dtype, retain_handle=True)
        if attrs is None:
            attrs = a
            row["mesh"] = measure(v.detach(), f, n.detach(), a)
        elif not torch.equal(a, attrs):
            raise ValueError("normal indices changed")
        return v, f, n, meta

    row["differences"] = motion_errors(sample, t, *sample(t))
    return valid(row["mesh"]) and all(v < 1e-6 for e in row["differences"] for k, v in e.items() if k != "delta")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    output = parser.parse_args().output
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=[])
    for angle in (30, 45, 60):
        for reverse in (False, True):
            x = [8., 2., 2., 2., 2., *pair(.001, angle, (2., .6)), 24., -37.]
            row = dict(x=x, reverse=reverse, angle_deg=angle, ok=False)
            try:
                row["ok"] = evaluate(row)
            except Exception as exc:
                row["error"] = repr(exc)[:400]
            report["rows"].append(row)
            output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
            print(angle, reverse, row["ok"], row.get("error", ""), flush=True)

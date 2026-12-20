"""Separate fresh grid transitions from solid topology under small center edits."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import torch

import solidgrad._solidgrad
from validate_roof_cuts import model


def check(circle, gap, n, delta):
    p = model([8., 2., 2., 2., 2., 10.-gap, 5., 2., 0., 0.], circle)
    t = p.initial_theta(dtype=torch.float64, requires_grad=False)

    def mesh(theta):
        v, f, normals, attrs, _, meta = p.forward_with_normals(
            theta, circle_segments=n, mesh_dtype=t.dtype, retain_handle=True)
        return v, f, meta, normals, attrs

    def metrics(v, f, normals, attrs):
        a, b, c = v[f.long()].unbind(1)
        tri = torch.cross(b-a, c-a, dim=1)
        bad = ((tri[:, None]*normals[attrs.long()]).sum(-1) <= 0).any(1)
        signed = (a*tri).sum()/6
        return dict(vertices=len(v), disagree=int(bad.sum()), signed_mm3=float(signed))

    dx = torch.zeros_like(t)
    dx[5] = delta
    row = dict(circle=circle, segments=n, gap_mm=gap, delta_mm=delta)
    try:
        v, f, m, normals, attrs = mesh(t-dx)
        row["start"] = metrics(v, f, normals, attrs)
        w, g, b, fresh, ids = mesh(t+dx)
        row.update(fresh=metrics(w, g, fresh, ids), same_signature=b.signature == m.signature,
                   same_indices=torch.equal(f, g))
        data = m.handle.evaluate_frozen_f64_bytes((t+dx).tolist())
        z = torch.frombuffer(bytearray(data), dtype=t.dtype).reshape(-1, 3)
        data = m.handle.evaluate_frozen_normals_f64_bytes((t+dx).tolist())
        replay = torch.frombuffer(bytearray(data), dtype=t.dtype).reshape(-1, 3)
        row["replay"] = metrics(z, f, replay, attrs)
        if row["same_indices"] and len(w) == len(z):
            row["max_position_mm"] = float((w-z).abs().max())
    except Exception as exc:
        row["error"] = repr(exc)[:400]
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = []
    for n in (24, 48):
        for circle in (False, True):
            for gap in (12/128, 24/(n+2)**2, .003):
                rows.append(check(circle, gap, n, 1e-5))
            # Stay just outside the construction margin at the destination.
            rows.append(check(circle, 2.1e-5, n, 1e-5))
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=rows)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")

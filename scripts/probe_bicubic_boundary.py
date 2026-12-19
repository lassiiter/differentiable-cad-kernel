"""Locate disagreeing triangle and normal pairs on bicubic graph blocks."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
import torch

import dcad._dcad
from validate_bicubic_block import cases, model, rotation


def check(x, count):
    p = model(x)
    v, f, n, attr, _, _ = p.forward_with_normals(
        p.initial_theta(dtype=torch.float64, requires_grad=False), circle_segments=count, mesh_dtype=torch.float64)
    points = v.numpy() @ rotation(x[-1])
    normals = n.numpy()[attr.numpy()] @ rotation(x[-1])
    triangles = points[f.numpy()]
    a, b, c = triangles.transpose(1, 0, 2)
    tri = np.cross(b-a, c-a)
    length = np.linalg.norm(tri, axis=1)
    tri /= length[:, None]
    cosine = np.sum(tri[:, None, :]*normals, axis=2).min(1)
    uv = triangles[:, :, :2]/x[:2]
    boundary = (np.minimum(np.abs(uv), np.abs(1-uv)) < 1e-10).any(axis=(1, 2))
    roof = (triangles[:, :, 2] > .1*x[2]).all(1)
    bad = cosine <= 0
    worst = cosine.argmin()
    return dict(segments=count, vertices=len(v), triangles=len(f),
                bad=int(bad.sum()), bad_roof_boundary=int((bad & boundary & roof).sum()),
                min_roof_vertical=float(tri[roof, 2].min()), min_cos=float(cosine[worst]),
                worst_triangle=triangles[worst].tolist(), worst_normals=normals[worst].tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = []
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(dcad._dcad.__file__).read_bytes()).hexdigest(), rows=rows)
    for i, x in enumerate(cases(True)):
        rows.append(dict(id=i, x=x, levels=[check(x, n) for n in (24, 48, 96)]))
        args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    for j in range(3):
        level = [r["levels"][j] for r in rows]
        print(level[0]["segments"], sum(s["bad"] for s in level),
              sum(s["bad_roof_boundary"] for s in level), min(s["min_cos"] for s in level))

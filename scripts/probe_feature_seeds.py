"""Separate feature coverage from analytical propagation on the public feature screen."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import torch

import solidgrad._solidgrad
from probe_kernel_features import FEATURES, build, volume


def check(name, h):
    p = build(name)
    x = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, _, _, _, meta = p.forward_with_normals(
        x, circle_segments=96, mesh_dtype=x.dtype, probe_h=h, retain_handle=True)
    stats = meta.handle.analytical_seeding_stats(h)
    a, b, c = v[f.long()].unbind(1)
    vol = (a*torch.cross(b, c, dim=1)).sum()/6
    gradient = torch.autograd.grad(vol, x)[0].item()
    ref = float(volume(name, 1.5+1e-20j).imag/1e-20)
    return dict(seeding=stats, gradient_mm2=gradient, reference_mm2=ref, relative=abs(gradient/ref-1))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  circle_segments=96, rows=[])
    for name in FEATURES:
        for h in (1e-4, 1e-6, 1e-8):
            row = dict(feature=name, h=h)
            try:
                row.update(check(name, h))
            except Exception as exc:
                row["error"] = repr(exc)[:400]
            report["rows"].append(row)
        args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")

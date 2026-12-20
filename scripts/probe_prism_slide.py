"""Measure motion of a redundant or nearly straight station on an extruded wall."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
import torch

import solidgrad
import solidgrad._solidgrad
from validate_opening_replay import measure, valid

OFFSETS = (0., 1e-8, 1e-7, 5e-7, 1e-6, 2e-6, 5e-6, 1e-5, 1e-4, .01, 1.)


def vectors(data):
    return np.frombuffer(data, dtype=np.float64).reshape(-1, 3)


def check(row):
    m = solidgrad.Model()
    x = m.param("station", 4.)
    y = row["offset_mm"]
    p = m.compile(m.extrude([(0., 0.), (x, y), (10., 0.), (10., 7.), (0., 7.)], (0., 0., 8.)))
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, n, a, _, meta = p.forward_with_normals(t, retain_handle=True, mesh_dtype=t.dtype)
    row["base"] = measure(v.detach(), f, n.detach(), a)
    base = meta.handle
    selected = v.detach()[:, 0] == 4.
    if selected.sum() != 2:
        raise ValueError("missing pair of stations")
    target = np.zeros(v.shape)
    target[selected.numpy(), 0] = 1.
    gradient, = torch.autograd.grad(v[selected, 0].mean(), t)
    vel = vectors(base.forward_velocities_bytes(0, 1e-6))
    row.update(gradient=gradient.item(), velocity_error=float(abs(vel-target).max()),
               adjoint_error=abs(gradient.item()-float(vel[selected.numpy(), 0].mean())),
               seeding=base.analytical_seeding_stats(1e-6))
    row["edits"] = []
    for h in (1e-5, 5e-6):
        q = dict(h=h)
        ends = []
        for sign in (1, -1):
            u = t.detach()+sign*h
            fresh = p.capture(u)
            if not base.same_mesh_layout(fresh):
                raise ValueError("index change")
            ends.append([vectors(fresh.vertices_f64_bytes()), vectors(base.evaluate_frozen_f64_bytes(u.tolist()))])
        for key, plus, minus in zip(("fresh", "frozen"), *ends, strict=True):
            q[key] = float(abs((plus-minus)/(2*h)-target).max())
        row["edits"].append(q)
    return (valid(row["base"]) and abs(gradient.item()-1) < 1e-6 and row["velocity_error"] < 1e-6
            and row["adjoint_error"] < 1e-9 and all(max(q["fresh"], q["frozen"]) < 1e-6 for q in row["edits"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=[])
    for y in OFFSETS:
        row = dict(offset_mm=y)
        try:
            row["ok"] = check(row)
        except Exception as exc:
            row.update(ok=False, error=repr(exc)[:300])
        report["rows"].append(row)
        args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
        print(y, row["ok"], row.get("gradient"), row.get("error", ""))
    raise SystemExit(int(not all(r["ok"] for r in report["rows"])))

"""Separate box fillet seeding error from tessellation error in radius derivatives."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import torch

import solidgrad._solidgrad
from probe_box_blends import analytic, model, PARAMETERS, SIZE
from validate_bore_arrays import motion
from validate_opening_replay import measure, valid
from validate_loft_motion import vectors

GRIDS = (24, 48, 64, 96)


def reference(r):
    return analytic("fillet", "all", r), analytic("fillet", "all", r+1e-20j).imag/1e-20


def volume(v, f):
    a, b, c = v[f.long()].unbind(1)
    return (a*torch.cross(b, c, dim=1)).sum()/6


def evaluate(row):
    r, n = row["x"][0], row["segments"]
    p = model("fillet", "all", r)
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, m, a, _, meta = p.forward_with_normals(t, circle_segments=n, mesh_dtype=t.dtype, retain_handle=True)
    row["rounded"] = measure(v.detach().float().double(), f, m.detach(), a)
    value = volume(v, f)
    g, = torch.autograd.grad(value, t)
    target, slope = reference(r)
    row.update(mm3=value.item(), slope=g.item(), exact_mm3=target, exact_slope=slope,
               relative_volume=abs(value.item()/target-1), relative_slope=abs(g.item()/slope-1))
    row["slopes"] = []
    for h in (5e-6, 1e-6):
        vals = []
        for s in (1, -1):
            x = [r+s*h]
            new = p.capture(x, circle_segments=n)
            mesh = vectors(new.vertices_f64_bytes())
            indices = torch.frombuffer(bytearray(new.triangles_u32_bytes()), dtype=torch.int32)
            frozen = vectors(meta.handle.evaluate_frozen_f64_bytes(x))
            vals.append([volume(mesh, indices.reshape(-1, 3)).item(), volume(frozen, f).item()])
        fresh, replay = [(a-b)/(2*h) for a, b in zip(*vals)]
        row["slopes"].append(dict(h=h, fresh=fresh, replay=replay,
                                  max_rel=max(abs(fresh/g.item()-1), abs(replay/g.item()-1))))
    native = motion(row, p, n, indices=[0], check_rounding=True)
    row["discrete"] = (valid(row["rounded"]) and valid(row["base"])
                       and all(q["max_rel"] < 1e-6 for q in row["slopes"])
                       and all(q["ok"] for q in row["probes"]))
    row["continuous"] = max(row["relative_volume"], row["relative_slope"]) < .01
    return native and row["discrete"] and row["continuous"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                size=SIZE, rows=[])
    for r in PARAMETERS:
        for n in GRIDS:
            row = dict(x=[r], segments=n)
            try:
                row["ok"] = evaluate(row)
            except Exception as exc:
                row.update(ok=False, error=repr(exc)[:420])
            data["rows"].append(row)
            print(r, n, row.get("discrete"), row.get("relative_slope"), row.get("error", ""), flush=True)
            args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")
    raise SystemExit(int(not all(row["ok"] for row in data["rows"])))

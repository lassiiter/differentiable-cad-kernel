"""Audit the three-bore footprint, winding and changes outside the base."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
import torch

import solidgrad._solidgrad
from validate_base_anchors import sample
from validate_divider import cases
from validate_narrow_web import sweep
from validate_three_bores import cases as orders, model


def inputs():
    for group, stocks in (("sweep", sweep()), ("orders", orders("dev")), ("random", orders("reserved")),
                          ("independent", cases(True, 295817)), ("base", cases(True, 839167)),
                          ("extra", cases(True, 638021))):
        for i, row in enumerate(stocks):
            for n in (24, 48):
                yield dict(group=group, id=i, x=row["x"], order=list(row["order"]), segments=n)


def digest(*fields):
    h = hashlib.sha256()
    for field in fields:
        h.update(field.tobytes())
    return h.hexdigest()


def check(r):
    x = r["x"]
    p = model(x, r["order"])
    t = p.initial_theta(dtype=torch.float64, requires_grad=False)
    v, f, n, a, _, meta = p.forward_with_normals(t, circle_segments=r["segments"], mesh_dtype=t.dtype,
                                                retain_handle=True)
    v, f, n, a = [q.numpy() for q in (v, f, n, a)]
    # In world coordinates, Rz(rz) Rx(rx) applied to the stock +Z axis.
    rx, rz = np.deg2rad(x[-2:])
    axis = np.array([np.sin(rz)*np.sin(rx), -np.cos(rz)*np.sin(rx), np.cos(rx)])
    base = (abs((v @ axis)[f]) < 1e-8).all(axis=1)
    r["triangles"] = int(base.sum())
    faces = np.frombuffer(meta.handle.triangle_faces_u32_bytes(), dtype=np.uint32)
    r["outside"] = digest(v, ~base, f[~base], n[a[~base]], faces)
    r["base"] = digest(f[base])
    # Four rational quadratic quarters sampled at 96 intervals apiece.
    q = np.array([sample(i) for i in range(97)])
    unit = 2*np.sum(q[:-1, 0]*q[1:, 1]-q[:-1, 1]*q[1:, 0])
    expected = 120.-unit*sum(x[k]**2 for k in (7, 10, 13))
    r["polygon_mm2"] = expected
    for key, vertices in (("precise", v), ("rounded", v.astype(np.float32).astype(np.float64))):
        u, w, z = vertices[f[base]].transpose(1, 0, 2)
        area = np.cross(z-u, w-u) @ axis / 2
        edges = ((z-u)**2+(w-u)**2+(w-z)**2).sum(1)
        quality = 4*np.sqrt(3.)*area/edges
        r[key] = dict(min_area_mm2=float(area.min()), error_mm2=float(abs(area.sum()-expected)),
                      min_quality=float(quality.min()), median_quality=float(np.median(quality)))
    return (r["precise"]["error_mm2"] < 1e-9 and r["rounded"]["error_mm2"] < 1e-4
            and min(r[k]["min_area_mm2"] for k in ("precise", "rounded")) > 0.)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=[])
    for row in inputs():
        try:
            row["ok"] = check(row)
        except Exception as exc:
            row.update(error=repr(exc)[:300], ok=False)
        report["rows"].append(row)
        if not row["ok"]:
            print(row["group"], row["id"], row["segments"], row.get("error", row.get("precise")), flush=True)
        if len(report["rows"]) % 16 == 0:
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in report["rows"])))

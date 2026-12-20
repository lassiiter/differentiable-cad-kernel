"""Exercise an indexed vertex loss through one real Adam proposal and its bisections."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess
import time

import torch

import solidgrad
import solidgrad._solidgrad
from check_bore_study import read
from validate_bore_correspondence import layouts
from validate_loft_motion import vectors
from validate_paired_squares import model


def inputs(independent):
    if not independent:
        for r in read(Path("docs/results/bore-switches/crossings.json")):
            yield {k: r[k] for k in ("seed", "id", "x", "reverse", "param", "delta")}
        return
    for seed in (804625, 804626):
        for i, x in enumerate(layouts(True, seed)):
            for j in range(5, 11):
                for delta in (-1e-5, 1e-5):
                    yield dict(seed=seed, id=i, x=x, reverse=bool(i % 2), param=j, delta=delta)


def same(a, b):
    return (a.signature == b.signature and a.num_vertices == b.num_vertices
            and a.num_corners == b.num_corners
            and a.triangles_u32_bytes() == b.triangles_u32_bytes()
            and a.attr_triangles_u32_bytes() == b.attr_triangles_u32_bytes()
            and a.triangle_faces_u32_bytes() == b.triangle_faces_u32_bytes())


def evaluate(r, guarded, *, program=None, segments=24):
    x, param, delta = r["x"], r["param"], r["delta"]
    p = program if program is not None else model(x, r["reverse"], disk="both")
    t = p.initial_theta(dtype=torch.float64, requires_grad=False)
    base = p.capture(t, circle_segments=segments)
    velocity = vectors(base.forward_velocities_bytes(param)).flatten()
    k = int(velocity.abs().argmax())
    if abs(float(velocity[k])) < .1:
        raise ValueError("weak direction")
    start = float(vectors(base.vertices_f64_bytes()).flatten()[k])
    target = start + math.copysign(.1, float(velocity[k])*delta)
    faces = base.triangles_u32_bytes()
    calls = []

    def loss(v, f, meta):
        calls.append(f.numpy().tobytes() == faces)
        return (v.flatten()[k]-target).square()

    opts = dict(require_same_mesh_layout=True) if guarded else {}
    bounds = [(z, z) if i != param else None for i, z in enumerate(x)]
    opt = solidgrad.TrustRegionAdam(p, lr=abs(delta), bounds=bounds, allow_topology_change=False,
                               circle_segments=segments, **opts)
    begin = time.perf_counter()
    result = opt.optimize(t, loss, steps=1)
    elapsed = 1000*(time.perf_counter()-begin)
    end = p.capture(result.theta, circle_segments=segments)
    full = t.clone()
    full[param] += delta
    trial = p.capture(full, circle_segments=segments)
    step = float(result.theta[param]-t[param])
    r.update(vertex=k//3, axis=k%3, full_aligned=same(base, trial),
             step=step, final_aligned=same(base, end), calls=calls, backtracks=result.total_backtracks,
             same_signature=base.signature == end.signature, ms=elapsed)
    if hasattr(base, "same_mesh_layout"):
        r["agreement"] = all(base.same_mesh_layout(h) == same(base, h) for h in (base, trial, end))
        r["layout_rejections"] = result.history[0].layout_rejections
    limit = result.total_backtracks
    expected = delta/(2**limit) if limit < 8 else 0.
    return bool(r["same_signature"] and abs(step-expected) < 1e-10
                and len(calls) == (2 if limit < 8 else 1) and r.get("agreement", True)
                and (not guarded or (all(calls) and r["final_aligned"] and r["layout_rejections"] == limit
                                     and (not r["full_aligned"] or limit == 0))))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--guarded", action="store_true")
    parser.add_argument("--independent", action="store_true")
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  guarded=args.guarded, independent=args.independent, rows=[])
    for i, row in enumerate(inputs(args.independent)):
        try:
            row["ok"] = evaluate(row, args.guarded)
        except Exception as exc:
            row.update(ok=False, error=repr(exc)[:320])
        report["rows"].append(row)
        if not row["ok"] or (i+1) % 10 == 0:
            print(i+1, row["ok"], row.get("error",""), flush=True)
        if not row["ok"] or (i+1) % 10 == 0 or i == 0:
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in report["rows"])))

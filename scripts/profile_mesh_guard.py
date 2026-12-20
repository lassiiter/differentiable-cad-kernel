"""Alternate direct layout comparisons and stable guarded/ordinary Adam steps."""

import argparse
import hashlib
import json
from pathlib import Path
import resource
import statistics
import subprocess
import time

import torch

import solidgrad
import solidgrad._solidgrad
from validate_bore_correspondence import layouts
from validate_mesh_guard import same
from validate_paired_squares import model


def profile(n):
    x = list(layouts(False, None))[1]
    p = model(x, disk="both")
    t = p.initial_theta(dtype=torch.float64, requires_grad=False)
    a = p.capture(t, circle_segments=n)
    y = t.clone()
    y[0] += 1e-5
    b = p.capture(y, circle_segments=n)
    if not (a.same_mesh_layout(b) and same(a, b)):
        raise ValueError("need an unchanged control layout")
    bounds = [None]+[(z, z) for z in x[1:]]
    row = dict(x=x, segments=n, vertices=a.num_vertices, triangles=a.num_triangles,
               normals=a.num_corners, raw_us=[], adam_ms=[])
    for i in range(11):
        order = [False, True] if i % 2 == 0 else [True, False]
        raw, adam = {}, {}
        for native in order:
            check = a.same_mesh_layout if native else lambda h: same(a, h)
            start = time.perf_counter_ns()
            for _ in range(100):
                if not check(b):
                    raise ValueError("layout changed")
            raw["native" if native else "python"] = (time.perf_counter_ns()-start)/1e5
        results = []
        for guarded in order:
            opt = solidgrad.TrustRegionAdam(p, lr=1e-5, circle_segments=n, bounds=bounds,
                                       require_same_mesh_layout=guarded)
            start = time.perf_counter_ns()
            result = opt.optimize(t, lambda v, f, meta: (v.square().mean()-100.).square(), steps=1)
            adam["guarded" if guarded else "default"] = (time.perf_counter_ns()-start)/1e6
            if result.total_backtracks or torch.equal(t, result.theta):
                raise ValueError("expected a stable nonzero step")
            results.append((result.theta.tolist(), result.best_loss, result.history[0].grad_norm))
        if results[0] != results[1]:
            raise ValueError("different fit results")
        row["raw_us"].append(raw)
        row["adam_ms"].append(adam)
        row["fit"] = results[0]
    for field in ("raw_us", "adam_ms"):
        print(n, field, {k: statistics.median(r[k] for r in row[field][1:]) for k in row[field][0]})
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  rows=[profile(n) for n in (24, 48)],
                  peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")

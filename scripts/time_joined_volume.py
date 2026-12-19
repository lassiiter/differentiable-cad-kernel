"""Paired single-CPU timings on eight placed programs at two mesh settings."""

import argparse
import json
import os
from pathlib import Path
import resource
from time import perf_counter_ns

import torch

from check_bore_study import require
from probe_joined_api import cases, completion, fingerprint, header
from validate_joined_torch import forward


def elapsed(fn, count):
    t = perf_counter_ns()
    for _ in range(count):
        fn()
    return (perf_counter_ns()-t)/count


def sample(row, study):
    p = completion(row)
    x = p.initial_theta()
    n = int(row["segments"])

    def capture():
        return p.capture_joined(x, circle_segments=n)

    q = capture()
    values = x.tolist()
    values[2] += .137
    delta = [.125]*len(values)

    def mesh_gradient():
        v, f, *_ = forward(p, x, q, n)
        a, b, c = (v[f.long()]-v.detach().mean(0)).unbind(dim=1)
        volume = (a*torch.linalg.cross(b, c)).sum()/6
        return torch.autograd.grad(volume, x)[0]

    operations = dict(capture=(capture, 1), height_trial=(lambda: q.trial(values), 1),
                      mesh_volume=(lambda: q.volume, 100), mesh_gradient=(mesh_gradient, 10))
    if study:
        def gradient():
            volume = p.joined_volume(x, circle_segments=n, pre_captured=q)
            return torch.autograd.grad(volume, x)[0]
        operations.update(solid_volume=(lambda: q.solid_volume, 1000),
                          rate=(lambda: q.solid_volume_rate(delta), 1000),
                          pull=(lambda: q.solid_volume_pullback(1.), 1000),
                          solid_gradient=(gradient, 100))
    times = {}
    for name, (fn, count) in operations.items():
        elapsed(fn, count)
        times[name] = [elapsed(fn, count) for _ in range(7)]
    return dict(case=row, mesh=fingerprint(q), ns=times,
                peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("output", type=Path)
    ap.add_argument("--study", action="store_true")
    args = ap.parse_args()
    cpu = min(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {cpu})
    data = dict(**header(), cpu=cpu, study=args.study, torch=torch.__version__,
                rows=[sample(row, args.study) for row in cases() if row["mask"] == 7])
    require(len(data["rows"]) == 16, "timing cohort")
    args.output.write_text(json.dumps(data, separators=(",", ":"), allow_nan=False)+"\n")

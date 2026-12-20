"""Matched captured and uncaptured 3x3 moment Jacobian timings, in ms."""

import argparse
import json
from pathlib import Path
import random
import resource
from statistics import median
from time import perf_counter_ns

import torch

from probe_bore_fit import moments
from probe_plate_moments import header, local, program, specs


def time_one(p, s, t, n, handle, mode):
    start = perf_counter_ns()
    if mode == "capture":
        captured = p.capture(t, circle_segments=n)
        end = perf_counter_ns()
        return dict(forward=(end-start)*1e-6, vertices=captured.num_vertices)
    if mode == "mesh":
        v, f, _ = p.forward(t, circle_segments=n, mesh_dtype=t.dtype, pre_captured=handle)
        y = moments(v, f)
    else:
        y = local(s, p.plate_moments(t, circle_segments=n, pre_captured=handle))
    middle = perf_counter_ns()
    j = torch.stack([torch.autograd.grad(r, t, retain_graph=i < 2)[0]
                     for i, r in enumerate(y.unbind())])
    end = perf_counter_ns()
    return dict(forward=(middle-start)*1e-6, jacobian=(end-middle)*1e-6, total=(end-start)*1e-6,
                values=y.tolist(), rates=j.tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--prior", action="store_true")
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    rng = random.Random(84842)
    jobs = []
    for s in specs(False):
        p = program(s)
        t = p.initial_theta()
        for n in (48, 128):
            h = p.capture(t, circle_segments=n)
            for mode in (["capture"] if args.prior else ["capture", "mesh", "continuous"]):
                for handle in ([None] if mode == "capture" else [None, h]):
                    row = dict(spec=s, segments=n, mode=mode, reused=handle is not None,
                               first=time_one(p, s, t, n, handle, mode), repeats=[])
                    data["rows"].append(row)
                    jobs.append(((p, s, t, n, handle, mode), row))
    for _ in range(12):
        rng.shuffle(jobs)
        for job, row in jobs:
            row["repeats"].append(time_one(*job))
    data["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")
    for key in sorted(set((r["segments"], r["mode"], r["reused"]) for r in data["rows"])):
        samples = [x for r in data["rows"] if key == (r["segments"], r["mode"], r["reused"])
                   for x in r["repeats"]]
        print(key, {k: median(x[k] for x in samples) for k in ("forward", "jacobian", "total")
                    if k in samples[0]})

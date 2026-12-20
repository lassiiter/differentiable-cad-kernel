"""Warm CPU cost including the drilled stock, capture and autograd."""

import argparse
import json
from pathlib import Path
import random
import resource
from statistics import median
from time import perf_counter_ns

import torch

from probe_bore_rims import cases, header, model, volume


def sample(program):
    t = program.initial_theta(dtype=torch.float64)
    start = perf_counter_ns()
    v, f, _, _, _, _ = program.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    forward = perf_counter_ns()
    loss = volume(v, f)
    backward = perf_counter_ns()
    torch.autograd.grad(loss, t)
    done = perf_counter_ns()
    return dict(vertices=len(v), forward_ms=(forward-start)*1e-6, reverse_ms=(done-backward)*1e-6)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    specs = [s for s in cases() if s["size"] != 1.]
    programs = [model(s) for s in specs]
    data = dict(**header(), rows=[dict(spec=s, first=sample(p), repeats=[])
                                  for s, p in zip(specs, programs, strict=True)])
    rng = random.Random(821)
    for _ in range(20):
        order = list(range(len(programs)))
        rng.shuffle(order)
        for i in order:
            data["rows"][i]["repeats"].append(sample(programs[i]))
    data["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    args.output.write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")
    for row in data["rows"]:
        print(row["spec"], {k: median(r[k] for r in row["repeats"]) for k in row["first"]})

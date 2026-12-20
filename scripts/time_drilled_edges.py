"""Time the same two drilled-plate requests and retain the old approximation error."""
import argparse
import json
from pathlib import Path
import random
import resource
from statistics import median
from time import perf_counter_ns

import torch

from probe_bore_rims import header, model, outside, volume


def sample(p):
    t = p.initial_theta(dtype=torch.float64)
    start = perf_counter_ns()
    v, f, n, a, _, meta = p.forward_with_normals(t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    end_capture = perf_counter_ns()
    loss = volume(v, f)
    rates, = torch.autograd.grad(loss, t)
    end_gradient = perf_counter_ns()
    data = meta.handle.export_step_bytes()
    end_export = perf_counter_ns()
    return dict(capture=(end_capture-start)*1e-6, gradient=(end_gradient-end_capture)*1e-6,
                step=(end_export-end_gradient)*1e-6, total=(end_export-start)*1e-6,
                vertices=len(v), faces=len(f), step_bytes=len(data), volume=loss.item(),
                rates=rates.tolist(), seeding=meta.handle.analytical_seeding_stats())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    cases = [s for s in outside() if not s["rounded"]]
    programs = [model(s) for s in cases]
    rng = random.Random(86382)
    data = dict(**header(), rows=[dict(spec=s, first=sample(p), repeats=[])
                                  for s, p in zip(cases, programs, strict=True)])
    for _ in range(12):
        for i in rng.sample(range(2), 2):
            data["rows"][i]["repeats"].append(sample(programs[i]))
    data["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")
    for row in data["rows"]:
        print(row["spec"]["treatment"], {k: median(r[k] for r in row["repeats"]) for k in
              ("capture", "gradient", "step", "total", "step_bytes", "vertices", "faces")})

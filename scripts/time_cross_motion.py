"""CPU cost for seven-parameter cross-drills at a fixed tessellation resolution."""

import argparse
import json
from pathlib import Path
import resource
from time import perf_counter_ns

import torch

from validate_cross_motion import cases, header, model


def trial(p):
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    start = perf_counter_ns()
    v, _, normals, _, _, meta = p.forward_with_normals(t, circle_segments=48, height_segments=1,
                                                      mesh_dtype=t.dtype, retain_handle=True)
    forward = perf_counter_ns()
    loss = v.square().mean()+normals.mean()
    before = perf_counter_ns()
    grad, = torch.autograd.grad(loss, t)
    reverse = perf_counter_ns()
    data = meta.handle.export_step_bytes()
    end = perf_counter_ns()
    if not torch.isfinite(grad).all() or not data:
        raise ValueError("invalid timing case")
    return dict(forward_ms=(forward-start)*1e-6, reverse_ms=(reverse-before)*1e-6,
                step_ms=(end-reverse)*1e-6, size=len(data), vertices=len(v))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    programs = [model(x, sign) for x, sign in cases(False)]
    for p in programs:
        trial(p)
    result = dict(**header(), rows=[dict(case=i, repeat=j, **trial(p))
                                    for j in range(10) for i, p in enumerate(programs)],
                  peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    args.output.write_text(json.dumps(result, allow_nan=False, separators=(",", ":"))+"\n")

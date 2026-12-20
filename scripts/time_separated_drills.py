"""CPU capture, reverse and retained STEP timing for one and two features."""

import argparse
import json
from pathlib import Path
import resource
from time import perf_counter_ns

import torch

import solidgrad as dc
from validate_separated_motion import header, inputs, model


def programs():
    for index, (x, order) in enumerate(inputs()):
        for length in (1, 2):
            yield dict(index=index, length=length, angle=x[19], order=order[:length]), model(x, order[:length])


def measure(meta, p):
    t = p.initial_theta(dtype=torch.float64)
    start = perf_counter_ns()
    try:
        v, _, normals, _, _, meta_out = p.forward_with_normals(
            t, circle_segments=48, height_segments=meta.get("height_rows", 1), mesh_dtype=t.dtype, retain_handle=True)
    except dc.SolidGradError as exc:
        return dict(**meta, refusal_ms=(perf_counter_ns()-start)*1e-6, reason=str(exc)[:300])
    end = perf_counter_ns()
    handle = meta_out.handle
    out = dict(**meta, forward_ms=(end-start)*1e-6, build_ms=handle.build_ms,
               capture_ms=handle.capture_ms, vertices=len(v))
    loss = v.square().mean()+normals.mean()
    start = perf_counter_ns()
    grad, = torch.autograd.grad(loss, t)
    split = perf_counter_ns()
    data = handle.export_step_bytes()
    end = perf_counter_ns()
    if not torch.isfinite(grad).all() or not data:
        raise ValueError(meta)
    out.update(reverse_ms=(split-start)*1e-6, step_ms=(end-split)*1e-6, size=len(data))
    values = t.detach().tolist()
    start = perf_counter_ns()
    try:
        replay = handle.evaluate_frozen_f64_bytes(values)
        out.update(replay_ms=(perf_counter_ns()-start)*1e-6, replay_bytes=len(replay))
    except dc.SolidGradError as exc:
        out.update(replay_refusal=str(exc)[:300])
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    fixtures = list(programs())
    result = dict(**header(), first=[measure(*f) for f in fixtures],
                  rows=[dict(repeat=j, **measure(*f)) for j in range(5) for f in fixtures],
                  peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    args.output.write_text(json.dumps(result, allow_nan=False, separators=(",", ":"))+"\n")

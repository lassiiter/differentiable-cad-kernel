"""Attempt a move from strict clearance to a contacted or clipped floor."""

import argparse
import json
from pathlib import Path

import torch

import solidgrad as dc
from probe_blind_drill import build, header
from probe_blind_limits import cases


def replay(spec):
    start = spec["end"]*(spec["limit"]-.001)
    p = build(spec["tilt"], spec["y"], spec["sign"], start)
    t = p.initial_theta(dtype=torch.float64)
    handle = p.forward_with_normals(t, circle_segments=48, height_segments=1,
                                    mesh_dtype=t.dtype, retain_handle=True)[-1].handle
    values = t.tolist()
    values[1] = spec["floor"]
    result = dict(**spec, start=start)
    for route, evaluate in (("position", handle.evaluate_frozen_f64_bytes),
                            ("normal", handle.evaluate_frozen_normals_f64_bytes)):
        try:
            result[route] = dict(size=len(evaluate(values)))
        except dc.SolidGradError as exc:
            result[route] = dict(refusal=str(exc)[:300], kind=type(exc).__name__)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), rows=[replay(spec) for spec in cases() if spec["margin"] <= 0.])
    args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")

"""Exercise the local partition margin without resetting the authored offset."""

import argparse
import json
import math
from pathlib import Path

import solidgrad as dc
import torch

from probe_blind_sampling import header, measure, model, valid, vectors
from validate_inclined_tips import selected


def margin(big):
    return big*math.tau/(24*math.ceil(math.pi/math.acos(1.-.001/big))*32)


def sample(row):
    s = row["spec"]
    p = model(s["x"], s["sign"], s["reverse"], fixed=True)
    t = p.initial_theta(dtype=torch.float64)
    original = p.capture(t, circle_segments=48, height_segments=1)
    for factor in (-1.05, -.95, .95, 1.05):
        u = t.detach().clone()
        u[2] += factor*margin(s["x"][0])
        v, f, n, a, _, meta = p.forward_with_normals(
            u, circle_segments=48, height_segments=1, mesh_dtype=t.dtype, retain_handle=True)
        end = dict(factor=factor, mesh=measure(v, f, n, a),
                   layout=original.same_mesh_layout(meta.handle), signature=original.signature == meta.signature)
        row["ends"].append(end)
        for name, evaluate, value in (("position", original.evaluate_frozen_f64_bytes, v),
                                      ("normal", original.evaluate_frozen_normals_f64_bytes, n)):
            try:
                replay = vectors(evaluate(u.tolist()))
                end[name] = float((replay-value).abs().max()) if replay.shape == value.shape else "size"
            except dc.SolidGradError as exc:
                end[name] = type(exc).__name__


def safe(end):
    if not valid(end["mesh"]):
        return False
    if end["layout"]:
        return end["signature"] and all(isinstance(end[k], float) and end[k] < 1e-7 for k in ("position", "normal"))
    return (abs(end["factor"]) > 1 and not end["signature"] and
            end["position"] == end["normal"] == "TopologyChangedError")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    for i, spec in selected():
        row = dict(i=i, spec=spec, ends=[])
        try:
            sample(row)
        except Exception as exc:
            row["error"] = repr(exc)[:300]
        data["rows"].append(row)
        print(i, [e["layout"] for e in row["ends"]], all(map(safe, row["ends"])), row.get("error", ""), flush=True)
    args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")

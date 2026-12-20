"""Try replay across a change in the angular subdivision of the inset corner."""
import argparse
import json
from pathlib import Path

import torch
import solidgrad as dc

from probe_plate_corners import corners
from validate_plate_finishes import plan, header, measure
from validate_bore_arrays import vectors


def sample(row):
    p = plan(row["spec"])
    t = p.initial_theta(dtype=torch.float64)
    def build(q):
        return p.forward_with_normals(q, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    v, _, _, _, _, meta = build(t)
    h = meta.handle
    row["vertices"] = len(v)
    for gap in (.002, .001001, .000999, .0005, .0001, .00001):
        u = t.detach().clone()
        u[2] += .001-gap
        q, f, n, a, _, m = build(u)
        end = dict(gap=gap, layout=h.same_mesh_layout(m.handle), signature=meta.signature == m.signature,
                   fresh=measure(q, f, n, a))
        row["ends"].append(end)
        for name, fun, dst in [("position", h.evaluate_frozen_f64_bytes, q),
                               ("normal", h.evaluate_frozen_normals_f64_bytes, n)]:
            try:
                y = vectors(fun(u.tolist()))
                end[name] = float((y-dst).abs().max()) if y.shape == dst.shape else "size"
            except dc.SolidGradError as exc:
                end[name] = type(exc).__name__


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    for s, gap in corners():
        if gap == .001:
            row = dict(spec=s, ends=[])
            data["rows"].append(row)
            try:
                sample(row)
            except Exception as exc:
                row["error"] = repr(exc)[:300]
            print(row.get("error",""), [(e["layout"], e["position"]) for e in row["ends"]], flush=True)
    args.output.write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")

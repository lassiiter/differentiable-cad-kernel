"""Identify which edges switch under a regular crossing edit."""

import argparse
import json
from pathlib import Path

import torch

from probe_crossing_motion import angle_study, header, MIX, model


def trace(spec, n, height, key, h):
    p = model(spec)
    t = p.initial_theta(dtype=torch.float64)
    direction = t.new_tensor(MIX+(.9,)) if key == "mixed" else torch.eye(7, dtype=t.dtype)[0]

    def build(u):
        return p.forward_with_normals(u, circle_segments=n, height_segments=height,
                                      mesh_dtype=t.dtype, retain_handle=True)

    v, f, _, _, _, info = build(t)
    q = t.detach()-h*direction
    moved, g, _, _, _, other = build(q)
    row = dict(**spec, segments=n, height_rows=height, direction=key, h=h,
               layout=info.handle.same_mesh_layout(other.handle),
               topology=info.signature == other.signature,
               vertices=[len(v), len(moved)], triangles=[len(f), len(g)])
    if v.shape == moved.shape:
        replay = torch.frombuffer(bytearray(info.handle.evaluate_frozen_f64_bytes(q.tolist())), dtype=t.dtype)
        row["replay"] = float((replay.reshape_as(v)-moved.detach()).abs().max())
    if f.shape == g.shape:
        ids = torch.where((f != g).any(1))[0]
        row["changed"] = int(len(ids))
        row["examples"] = [dict(id=int(i), before=f[i].tolist(), after=g[i].tolist(),
                                coordinates=v[f[i].long()].detach().tolist()) for i in ids[:6]]
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--sweep", action="store_true")
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    for spec in list(angle_study(True))[-2:]:
        for n in ((48,) if args.sweep else (24, 48)):
            for height in ((2,) if args.sweep else (1, 2, 4)):
                for key in ("r0", "mixed"):
                    for h in ([i*5e-7 for i in range(21)] if args.sweep else (5e-6, 1e-6)):
                        row = trace(spec.copy(), n, height, key, h)
                        data["rows"].append(row)
                        print(spec["order"], n, height, key, h, row["layout"], row.get("changed"), flush=True)
                        args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")

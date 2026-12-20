"""Separate a triangle permutation from a change of connectivity after an edit."""
import argparse
import json
import math
from pathlib import Path

import torch
from validate_pattern_rims import NAMES, MIX, header, specs, plan
from validate_bore_arrays import vectors


def faces(f):
    return {tuple(sorted(tri)) for tri in f.tolist()}


def sample(row):
    p = plan(row["spec"])
    t = p.initial_theta(dtype=torch.float64)

    def run(q):
        return p.forward_with_normals(q, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)

    v, f, n, _, _, m = run(t)
    h = m.handle
    dv = vectors(h.forward_velocities_bytes(4))
    rigid = torch.stack((-v[:, 1], v[:, 0]-t[5], v[:, 2]*0.), dim=1)*math.pi/180.
    row["rigid"] = float((rigid.detach()-dv).abs().max())
    base = faces(f)
    for name, d in zip((*NAMES, "mixed"), (*torch.eye(len(t), dtype=t.dtype), t.new_tensor(MIX)), strict=True):
        for step in (1e-5, -1e-5, 5e-6, -5e-6):
            q = t.detach()+d*step
            w, g, _, _, _, other = run(q)
            ok = h.same_mesh_layout(other.handle)
            row["edits"].append(dict(direction=name, step=step, layout=ok,
                                     changed=int((f != g).any(1).sum()) if f.shape == g.shape else None,
                                     removed=len(base-faces(g)) if not ok else 0))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--stride", type=int, default=1)
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    for i, s in enumerate(list(specs())[::args.stride]):
        row = dict(spec=s, edits=[])
        data["rows"].append(row)
        sample(row)
        print(i, row["rigid"], sum(not e["layout"] for e in row["edits"]),
              max(e["removed"] for e in row["edits"]), flush=True)
        args.output.write_text(json.dumps(data, allow_nan=False)+"\n")

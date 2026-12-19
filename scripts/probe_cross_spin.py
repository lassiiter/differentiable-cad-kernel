"""Account for all mesh motion under pure drill spin, including new stock nodes."""

import argparse
import json
import math
from pathlib import Path

import torch

from validate_cross_motion import cases, header, model, oracle, vectors


def measure(x, sign, n):
    p = model(x, sign)
    t = p.initial_theta(dtype=torch.float64)
    v, _, _, _, _, meta = p.forward_with_normals(
        t, circle_segments=n, height_segments=1, mesh_dtype=t.dtype, retain_handle=True)
    rate = vectors(meta.handle.forward_velocities_bytes(4))
    direction = [0., 0., 0., 0., 1., 0., 0.]
    ref = oracle(x, sign, v.detach(), rate, direction)
    _, r, y, z, spin, pose, _ = x
    # Undo the pose, then locate the extra seam independently on each branch.
    c, s = math.cos(math.radians(pose)), math.sin(math.radians(pose))
    _, b, h = v.detach().T
    dy, dz = (c*b+s*h-y)/r, (c*h-s*b-z)/r
    u = math.radians(spin)
    seam = torch.hypot(dy-math.sin(u), dz+sign*math.cos(u)) < 1e-8
    speeds = rate.norm(dim=1)
    return dict(x=x, sign=sign, segments=n, vertices=len(v), topology=meta.signature.vertices,
                reference=ref, moving=int((speeds > 1e-9).sum()),
                moving_seams=int((speeds[seam] > 1e-9).sum()),
                other_speed=float(speeds[~seam].max()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = [measure(x, sign, n) for reserved in (False, True)
            for x, sign in cases(reserved) for n in (24, 48)]
    args.output.write_text(json.dumps(dict(**header(), rows=rows),
                                      allow_nan=False, separators=(",", ":"))+"\n")
    print([(i, r["segments"], r["vertices"], r["moving"]) for i, r in enumerate(rows)
           if r["moving"] != 2 or r["vertices"] != r["topology"]])

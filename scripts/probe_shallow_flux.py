"""Separate volume-rate contributions by surface on shallow perpendicular cuts."""

import argparse
import json
import math
from pathlib import Path

import torch

from probe_floor_sampling import sizes, varied, vectors
from probe_floor_slopes import header, measure, model, target, valid, volume


def flux(x):
    p = model(x, 1, False)
    t = p.initial_theta(dtype=torch.float64)
    v, f, n, a, _, meta = p.forward_with_normals(
        t, circle_segments=48, height_segments=1, mesh_dtype=t.dtype, retain_handle=True)
    rate = torch.autograd.grad(volume(v, f), t)[0][1].item()
    mesh = measure(v.detach(), f, n.detach(), a)
    dv = vectors(meta.handle.forward_velocities_bytes(1))
    big, r, offset, height, _, pose, tx, tilt, floor, _ = x
    assert tilt == 0.
    c, s = math.cos(math.radians(pose)), math.sin(math.radians(pose))
    u, w, h = v.detach().T
    x0, y, z = u-tx, w*c+h*s, h*c-w*s
    f = f.long()
    # Use the true split normals to distinguish planar, stock and cutter
    # triangles even when all three vertices are on a common trim.
    nx, ny, nz = n.detach()[a.long()].unbind(-1)
    nz = c*nz-s*ny
    plane = (nx.abs() > 1.-1e-10).all(dim=1)
    caps = (nz.abs() > 1.-1e-10).all(dim=1)
    stock = ((torch.hypot(x0, y)-big).abs() < 1e-8)[f].all(dim=1) & ~caps & ~plane
    cutter = ~(caps | plane | stock)
    assert (x0[f[plane]]-floor).abs().max() < 1e-8
    assert (torch.hypot(y-offset, z-height)[f[cutter]]-r).abs().max() < 1e-8
    v0, v1, v2 = v.detach()[f].unbind(1)
    area = torch.cross(v1-v0, v2-v0, dim=1)
    terms = (area*dv[f].sum(1)).sum(1)/6.
    parts = {name: float(terms[mask].sum()) for name, mask in
             (("stock", stock), ("cutter", cutter), ("caps", caps), ("floor", plane))}
    assert abs(sum(parts.values())-rate) < 1e-9
    return dict(x=x, rate=rate, target=target(x)["radius"], parts=parts, mesh=mesh, valid=valid(mesh))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    for i, x in enumerate((*sizes(), *varied())):
        try:
            row = flux(x)
            if not row["valid"] or abs(row["rate"]/row["target"]-1.) >= .01:
                print(i, row["target"], row["rate"], row["parts"], flush=True)
        except Exception as exc:
            row = dict(x=x, error=repr(exc)[:300])
            print(i, row["error"], flush=True)
        data["rows"].append(row)
    args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")

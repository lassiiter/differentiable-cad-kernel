"""Compare a fixed material normal across meshes of different sizes."""

import argparse
import json
import math
from pathlib import Path

import torch

from probe_four_drill_motion import header, histories, local, model


def run(j, resolution, length=4, all_tools=False):
    spec = list(histories())[j]
    program, x = model(spec, length)
    theta = program.initial_theta(dtype=torch.float64)

    def sample(t):
        return program.forward_with_normals(t, circle_segments=resolution, height_segments=1,
                                            mesh_dtype=t.dtype, retain_handle=True)

    v, f, m, a, _, meta = sample(theta)
    for i in (spec["order"][:length] if all_tools else (0, 1)):
        r, y, z, spin, _ = x[5*i:5*i+5]
        s, c = math.sin(math.radians(spin)), math.cos(math.radians(spin))
        # Negative tool-axis branch on the stock, on the cutter side
        # of the crease. The inward normal moves one degree per degree.
        w = y+r*s
        point = theta.new_tensor([-math.sqrt(25.-w*w), w, z-r*c])
        normal = theta.new_tensor([0., -s, c])
        tangent = theta.new_tensor([0., -c, -s])
        angle = i*spec["angle"]
        on_point = (local(v.detach(), angle)-point).abs().amax(1) < 1e-8
        on_wall = (local(m.detach(), angle)-normal).abs().amax(1) < 1e-8
        ids = a[on_point[f.long()] & on_wall[a.long()]].long().unique()
        if ids.numel() == 0:
            raise ValueError((j, resolution, i))

        def loss(normals):
            return local(normals[ids], angle).mean(0)@tangent

        g, = torch.autograd.grad(loss(m), theta, retain_graph=True)
        k = 5*i+3
        for h in (5e-6, 1e-6):
            ends = []
            for side in (1, -1):
                u = theta.detach().clone()
                u[k] += side*h
                other = sample(u)
                match = meta.handle.same_mesh_layout(other[-1].handle)
                ends.append(dict(layout=match, loss=float(loss(other[2])) if match else None))
            rate = (ends[0]["loss"]-ends[1]["loss"])/(2*h) if all(e["layout"] for e in ends) else None
            yield dict(id=j, segments=resolution, tool=i, point=point.tolist(), normal=normal.tolist(),
                       attrs=ids.tolist(), h=h, ends=ends, fresh=rate, analytical=float(g[k]), target=math.pi/180.)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    for j in (80, 81, 104, 105):
        for resolution in (24, 48):
            data["rows"].extend(run(j, resolution))
            args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")

"""Compare rim velocities with and without the fourth seam weld."""

import argparse
import json
import math
from pathlib import Path

import torch
import solidgrad as dc

from probe_cross_drill_motion import header, measure, volume
from probe_separated_drills import features, histories, reference
from validate_blind_motion import speeds
from validate_cross_motion import probe_directions
from validate_oblique_motion import oracle

NAMES = tuple(f"{name}{i}" for i in range(4) for name in ("r", "y", "z", "spin", "end"))
MIX = (.3, -.4, .5, .8, -.6, -.5, .4, .3, -.7, .5, .7, .6, -.4, .5, .8, -.6, -.7, .5, -.8, .3)


def model(spec, length=4):
    m = dc.Model()
    x = [None]*20
    for i, r, y, z, end, _ in features(spec):
        x[i*5:i*5+5] = [r, y, z, spec["spins"][i] if "spins" in spec else 19., end]
    params = [m.param(k, v) for k, v in zip(NAMES, x, strict=True)]
    stock = m.cylinder(5., 16., segments=48)
    for i in spec["order"][:length]:
        r, y, z, spin, end = params[5*i:5*i+5]
        tool = m.cylinder(r, 7.+end, segments=48).translate(0., 0., -7.)
        tool = tool.rotate(0., 90., spin).translate(0., y, z)
        stock = stock-tool.rotate(0., 0., i*spec["angle"])
    return m.compile(stock), x


def local(v, angle):
    x, y, z = v.T
    c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
    return torch.stack([c*x+s*y, c*y-s*x, z], dim=1)


def motion(x, angle, v, velocity, d):
    refs = []
    for i in range(4):
        r, y, z, spin, end = x[5*i:5*i+5]
        dr, dy, dz, ds, de = d[5*i:5*i+5]
        point, speed = local(v, i*angle), local(velocity, i*angle)
        base = [5., r, y, z, spin, 0., 0., 0.]
        direction = [0., dr, dy, dz, ds, 0., 0., 0.]
        if end < 5.:
            ref = speeds(base+[end, 7.], 1, point, speed, direction+[de, 0.], False, False)
        else:
            ref = oracle(base, 1, point, speed, direction)
        refs.append(ref)
    return dict(features=refs, error=max(r["error"] for r in refs), seams=sum(r["seams"] for r in refs))


def run(row, spec):
    p, row["x"] = model(spec)
    t = p.initial_theta(dtype=torch.float64)
    assert t.tolist() == row["x"]

    def sample(u):
        return p.forward_with_normals(u, circle_segments=row["segments"], height_segments=row.get("height_rows", 1),
                                      mesh_dtype=t.dtype, retain_handle=True)

    v, f, m, a, _, meta = sample(t)
    row["mesh"] = measure(v.detach(), f, m.detach(), a)
    row["seeding"] = meta.handle.analytical_seeding_stats()
    row["target"] = reference(spec)
    grad, = torch.autograd.grad(volume(v, f), t, retain_graph=True)
    row["rates"] = dict(zip(NAMES, grad.tolist(), strict=True))
    row["steps"] = []  # STEP is checked separately on these orders.
    row["sign"] = spec["angle"]
    probe_directions(row, t, (v, f, m, a), meta, sample, NAMES, t.new_tensor(MIX),
                     motion, seams=8-sum(spec["blind"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--ids", nargs="+", type=int, default=[80, 81, 104, 105])
    parser.add_argument("--height-rows", type=int, default=1)
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    for j in args.ids:
        spec = list(histories())[j]
        for resolution in (24, 48):
            row = dict(id=j, order=spec["order"], segments=resolution, ok=False)
            if args.height_rows != 1:
                row["height_rows"] = args.height_rows
            try:
                run(row, spec)
            except Exception as exc:
                row["error"] = repr(exc)[:300]
            data["rows"].append(row)
            print(j, resolution, row["ok"], sum(p["ok"] for p in row.get("probes", [])),
                  row.get("error", ""), flush=True)
            args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")

"""Measure the ligament through a transverse bore on the local centerline."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
import torch

from probe_cross_drill import header, model
from probe_cross_drill_motion import measure, valid, volume


def cases():
    for gap in (.01, .003, .001, .0003, .0001, 0.):
        for azimuth in (0., 180./158, 17.):
            for side in (1, -1):
                for direction in (1, -1):
                    yield dict(gap=gap, azimuth=azimuth, side=side, direction=direction)


def hits(v, f, side, azimuth):
    # Intersect each triangle with X = 0 and Z = 8 in the actual
    # drill frame. Collapse repeated hits on a common edge or vertex.
    a = math.radians(azimuth)
    x, y, z = v.detach().numpy().T
    x, y = math.cos(a)*x+math.sin(a)*y, side*(math.cos(a)*y-math.sin(a)*x)
    ijk = f.long().numpy()
    u, w = x[ijk], z[ijk]-8.
    areas = u*np.roll(w, -1, axis=1)-w*np.roll(u, -1, axis=1)
    det = areas.sum(axis=1)
    keep = abs(det) > 1e-14
    weights = np.roll(areas[keep], -1, axis=1)/det[keep, None]
    ray = (y[ijk][keep]*weights).sum(axis=1)[weights.min(axis=1) >= -1e-9]
    ordered = np.sort(ray)
    return [float(q) for i, q in enumerate(ordered) if i == 0 or q-ordered[i-1] > 1e-9]


def screen(conf):
    row = dict(**conf, ok=False)
    side, angle = conf["side"], conf["azimuth"]
    p = model(side*(3.5-conf["gap"]), conf["direction"], 0., angle)
    try:
        t = p.initial_theta(dtype=torch.float64, requires_grad=True)
        v, f, m, a, _, meta = p.forward_with_normals(t, circle_segments=48, height_segments=1,
                                                    mesh_dtype=t.dtype, retain_handle=True)
        mesh = measure(v.detach(), f, m.detach(), a)
        ray = hits(v, f, side, angle)
        row.update(mesh=mesh, ray=ray, seeding=meta.handle.analytical_seeding_stats(),
                   slope=torch.autograd.grad(volume(v, f), t)[0].item())
        if len(ray) == 4:
            row["wall"] = ray[-1]-ray[-2]
            row["ok"] = valid(mesh) and row["wall"] > 0. and conf["gap"] > 0.
    except Exception as exc:
        row["error"] = repr(exc)[:300]
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = dict(**header(), rows=[])
    for conf in cases():
        row = screen(conf)
        result["rows"].append(row)
        print(*conf.values(), row["ok"], row.get("wall"), row.get("error", "")[:80], flush=True)
        args.output.write_text(json.dumps(result, allow_nan=False, separators=(",", ":"))+"\n")

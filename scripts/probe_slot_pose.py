"""Check motion of all eight end junctions as well as the frozen and fresh meshes."""
import argparse
from itertools import product
import json
import math
from pathlib import Path

import torch

import probe_obround_slots as slots
from validate_bore_arrays import vectors

NAMES = ("radius", "span", "angle", "shift")
MIX = (.3, -.4, .6, -.35)


def junctions(p, s, t):
    v, _, _, _, _, meta = p.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    velocities = torch.stack([vectors(meta.handle.forward_velocities_bytes(i)) for i in range(4)])
    c, a = math.cos(math.radians(s["angle"])), math.sin(math.radians(s["angle"]))
    r, length = s["q"]
    ends = (0., 10.) if s["cut"] else (-1., 11.)
    for i, j, z in product((-1, 1), (-1, 1), ends):
        x = c*i*length/2.-a*j*r
        y = a*i*length/2.+c*j*r
        q = t.new_tensor([10.+s["shift"]+x, 7.5+y, z])
        expected = t.new_tensor([[-j*a, j*c, 0.], [i*c/2., i*a/2., 0.],
                                 [-math.radians(y), math.radians(x), 0.], [1., 0., 0.]])
        distances = (v.detach()-q).norm(dim=1)
        idx = int(distances.argmin())
        yield dict(corner=[i, j, z], index=idx, distance=float(distances[idx]),
                   expected=expected.tolist(), actual=velocities[:, idx].tolist())


@torch.no_grad()
def angular_volume(p, t):
    # A rigid rotation preserves the exact integral. A world-aligned
    # discretization can have a nonzero derivative even on a stable plan.
    h = p.capture(t, circle_segments=48)
    delta = t.new_tensor([0., 0., 1e-5, 0.])
    values = []
    for q in (t+delta, t-delta):
        v, f, _, _, _, meta = p.forward_with_normals(
            q, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
        frozen = vectors(h.evaluate_frozen_f64_bytes(q.tolist()))
        same = h.same_mesh_layout(meta.handle)
        values.append(dict(layout=same, fresh=float(slots.volume(v, f)),
                           frozen=float(slots.volume(frozen, f)) if same else None))
    return values


def run(row):
    s = row["spec"]
    p = slots.plan(s, pose=True)
    t = p.initial_theta(dtype=torch.float64)
    assert tuple(p.param_names) == NAMES
    volume, rates = slots.target(s, s["q"])
    row["corners"] = list(junctions(p, s, t))
    slots.probe(row, p, t, volume, rates+[0., 0.], NAMES, MIX)
    row["angular_volume"] = angular_volume(p, t)
    row["ok"] &= all(
        e["distance"] < 1e-8 and all(math.dist(a, b) < 1e-6
                                   for a, b in zip(e["actual"], e["expected"], strict=True))
        for e in row["corners"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**slots.header(), rows=[])
    for i, s in enumerate(slots.cases()):
        row = dict(spec=dict(s, shift=0.), ok=False)
        data["rows"].append(row)
        try:
            run(row)
        except (slots.dc.SolidGradError, ValueError, RuntimeError) as exc:
            row.update(error=str(exc), ok=False)
        print(i, row["ok"], sum(e["ok"] for e in row.get("probes", [])), row.get("error", ""), flush=True)
        args.output.write_text(json.dumps(data, allow_nan=False)+"\n")

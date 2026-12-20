"""Find each obround vertex whose radius velocity disagrees with replay."""
import argparse
import json
import math
from pathlib import Path

import torch

from probe_obround_slots import cases, header, plan
from validate_bore_arrays import vectors


@torch.no_grad()
def localize(spec, step):
    p = plan(spec)
    t = p.initial_theta(dtype=torch.float64)
    v, _, _, _, _, meta = p.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    h = meta.handle
    dv = vectors(h.forward_velocities_bytes(0))
    delta = t.new_tensor([step, 0.])
    plus, minus = (vectors(h.evaluate_frozen_f64_bytes(q.tolist())) for q in (t+delta, t-delta))
    replay = (plus-minus)/(2*step)
    error = (dv-replay).abs().amax(1)
    angle = math.radians(spec["angle"])
    c, s = math.cos(angle), math.sin(angle)
    rot = t.new_tensor([[c, -s, 0.], [s, c, 0.], [0., 0., 1.]])
    points = (v-v.new_tensor([10., 7.5, 0.])) @ rot
    radius, span = spec["q"]
    # A false straight-wall constraint would impose vy = sign(y)
    # in addition to the true radial constraint n.v = 1. Solve both.
    mismatches = []
    for i in torch.where(error > 1e-6)[0].tolist():
        x, y, z = points[i].tolist()
        dx = x-math.copysign(span/2., x)
        radial = [dx/radius, y/radius, 0.] if abs(x) > span/2. else None
        extra_plane = [(radius-abs(y))/dx, math.copysign(1., y), 0.] if radial else None
        mismatches.append(dict(index=i, xyz=[x, y, z], forward=(dv[i]@rot).tolist(),
                               replay=(replay[i]@rot).tolist(), radial=radial,
                               plane_gap=abs(abs(y)-radius), extra_plane=extra_plane))
    return dict(spec=spec, step=step, vertices=len(v), maximum=float(error.max()), misses=mismatches)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--sweep", action="store_true")
    args = parser.parse_args()
    if args.sweep:
        specs = [dict(cut=True, split=False, angle=27.+i/20., q=[1., 6.]) for i in range(-20, 21)]
        steps = (1e-5,)
    else:
        specs, steps = list(cases()), (1e-5, 5e-6)
    data = dict(**header(), rows=[localize(s, step) for s in specs for step in steps])
    args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")
    for i, row in enumerate(data["rows"]):
        print(i//len(steps), row["spec"]["angle"], row["step"], row["vertices"], len(row["misses"]), row["maximum"])

"""Fingerprint the 112 established two-hole captures under both builds."""

import argparse
import hashlib
import json
from pathlib import Path

import torch

from validate_separated_motion import CONFIRM, MIX, NAMES, SEED, header, inputs, model, volume


def digest(buf):
    return hashlib.sha256(buf).hexdigest()


def run(x, order, resolution):
    p = model(x, order)
    t = p.initial_theta(dtype=torch.float64)
    v, f, m, a, ids, meta = p.forward_with_normals(t, circle_segments=resolution, height_segments=1,
                                                   mesh_dtype=t.dtype, retain_handle=True)
    h = meta.handle
    rng = torch.Generator().manual_seed(289)
    w, z = [torch.randn(q.shape, dtype=t.dtype, generator=rng)/len(q) for q in (v, m)]
    rev = [torch.autograd.grad(loss, t, retain_graph=True)[0].tolist()
           for loss in (volume(v, f), (v*w).sum(), (m*z).sum())]
    u = (t.detach()+t.new_tensor(MIX)*1e-6).tolist()
    return dict(mesh=[digest(q.detach().numpy().tobytes()) for q in (v, f, m, a, ids)],
                step=digest(h.export_step_bytes()), seeding=h.analytical_seeding_stats(),
                velocities=[digest(h.forward_velocities_bytes(i)) for i in range(len(NAMES))],
                replay=[digest(h.evaluate_frozen_f64_bytes(u)), digest(h.evaluate_frozen_normals_f64_bytes(u))],
                reverse=rev)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    for seed in (None, SEED, CONFIRM):
        for j, (x, order) in enumerate(inputs(seed == SEED, seed == CONFIRM)):
            for n in (24, 48):
                row = dict(id=j, seed=seed, order=order, segments=n, x=x)
                row.update(run(x, order, n))
                data["rows"].append(row)
                args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
            print(seed, j, flush=True)

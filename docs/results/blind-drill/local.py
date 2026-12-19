"""Locate spin discrepancies for the two forward pilot cases."""

import torch
from validate_blind_motion import configurations, model, vectors
for i in [0, 13]:
    x, sign = list(configurations())[i]
    p = model(x, sign, False)
    t = p.initial_theta(dtype=torch.float64)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=48, height_segments=1, mesh_dtype=t.dtype, retain_handle=True)
    v, *_, meta = sample(t)
    rate = vectors(meta.handle.forward_velocities_bytes(4))
    u = t.detach().clone()
    u[4] += 1e-06
    w, *_ = sample(u)
    dv = (w - v.detach()) / 1e-06
    ids = torch.where((rate - dv).abs().amax(1) > 1e-06)[0]
    print(i, len(ids))
    for j in ids[:3]:
        print(int(j), v[j].tolist(), rate[j].tolist(), dv[j].tolist())

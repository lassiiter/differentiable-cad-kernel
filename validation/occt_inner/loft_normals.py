"""Order-independent split-normal loss, separate from vertex position losses."""

import json

import numpy as np
import torch

from loft import program
from models import SCRATCH, environment, serialize


def trial(n, x, direction):
    p = program(x, n)
    t = torch.tensor(x, dtype=torch.float64, requires_grad=True)

    def sample(z):
        return p.forward_with_normals(z, circle_segments=32, height_segments=2,
                                      mesh_dtype=torch.float64, retain_handle=True)

    def objective(normals):
        return (normals @ direction).square().mean()

    _, _, normals, _, _, meta = sample(t)
    exact = torch.autograd.grad(objective(normals), t)[0].numpy()
    unit_error = float(abs(normals.detach().norm(dim=1)-1).max())

    def evaluate(z, mode):
        if mode == "fresh":
            nn = sample(z)[2]
        else:
            buf = meta.handle.evaluate_frozen_normals_f64_bytes(z.tolist())
            nn = torch.from_numpy(np.frombuffer(buf, np.float64).copy().reshape(-1, 3))
        assert len(nn) == len(normals)
        return float(objective(nn))

    probes = []
    for mode, steps in [("fresh", [1e-4, 1e-5]), ("frozen", [5e-6, 1e-6])]:
        for h in steps:
            try:
                fd = np.array([(evaluate(t.detach()+d, mode)-evaluate(t.detach()-d, mode))/(2*h)
                               for d in torch.eye(3, dtype=torch.float64)*h])
                delta = abs(exact-fd)
                probes.append(dict(mode=mode, h=h, fd=fd, error=delta,
                                   ok=bool(np.allclose(exact, fd, rtol=1e-5, atol=1e-8))))
            except Exception as e:
                probes.append(dict(mode=mode, h=h, exception=repr(e), ok=False))
    return dict(profile=n, normals=len(normals), unit_error=unit_error, jac=exact, probes=probes,
                ok=bool(unit_error < 1e-10 and all(p["ok"] for p in probes)))


if __name__ == "__main__":
    direction = torch.tensor([.4, -.6, .7], dtype=torch.float64)
    direction = direction/direction.norm()
    x = [200., 48., .6]
    rows = [trial(n, x, direction) for n in [16, 32]]
    data = dict(environment=environment(), x=x, direction=direction.numpy(), segments=32, cases=rows)
    SCRATCH.mkdir(exist_ok=True, parents=True)
    (SCRATCH/"loft_normals.json").write_text(json.dumps(data, indent=2, default=serialize,
                                                         allow_nan=False)+"\n", encoding="utf8")
    print([(r["profile"], r["ok"], r["jac"]) for r in rows])
    assert all(r["ok"] for r in rows)

"""Check that all circular caps use the wall budget, including above its limit."""
import json
import math
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from models import environment, moments, serialize
import operations as ops


def check(kind, n):
    x = np.array([6.])
    m = solidgrad.Model()
    t = m.param("r", x[0])
    if kind == "Annulus":
        p = m.compile(m.revolve([(t, 0), (10, 0), (10, 15), (t, 15)]))
        ref = cq.Solid.makeCylinder(10., 15.).cut(cq.Solid.makeCylinder(6., 15.))
        exact_grad = -math.tau*6*15
    else:
        p = m.compile(ops.build(kind, t, m))
        ref = ops.reference(kind, x[0])
        exact_grad = math.tau*6*15 if kind == "Cylinder" else math.pi*15*(7+2*6)/3
    assert ref.isValid()
    ops.SEGMENTS = n
    mesh = ops.mesh_check(p, x, ref)
    q = torch.tensor(x, dtype=torch.float64, requires_grad=True)
    v, f, _ = p(q, circle_segments=n, mesh_dtype=torch.float64)
    z = moments(v, f)[0]
    grad = torch.autograd.grad(z, q)[0].item()
    k = min(n, 512)
    factor = math.sin(math.tau/k)/(math.tau/k)
    target = exact_grad*factor
    return dict(request=n, capped=k, mesh=mesh, grad=grad, polygon_grad=target,
                solid_grad=exact_grad, error=abs(grad-target),
                ok=mesh["ok"] and abs(grad-target) < 1e-5)


if __name__ == "__main__":
    data = dict(environment=environment(), cases={})
    for kind in ["Cylinder", "Cone", "Annulus"]:
        cases = data["cases"][kind] = []
        for n in [384, 512, 513, 768]:
            row = ops.attempt(lambda: check(kind, n))
            cases.append(row)
            print(kind, n, row["ok"], row.get("mesh", {}).get("bad_directed_edges"),
                  row.get("exception", row.get("error")), flush=True)
            Path(sys.argv[1]).write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for rows in data["cases"].values() for r in rows)))

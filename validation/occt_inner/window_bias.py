"""Post-fit diagnostic only. Estimate parameter bias from discretization at the held-out vector."""
import json
from pathlib import Path
import sys

import numpy as np
import torch

from window_fit import PARAM, SCALE, observe, program, environment, serialize
from models import moments


def audit(fitted, n):
    z = np.array(fitted["withheld"])
    target = observe(z)
    assert np.allclose(target, fitted["target"], rtol=1e-12, atol=1e-10)
    x = torch.tensor(z, requires_grad=True)
    v, f, _ = program(z)(x, circle_segments=n, height_segments=2, mesh_dtype=torch.float64)
    a, b, c = v[f.long()].unbind(1)
    area = torch.linalg.cross(b-a, c-a).norm(dim=1).sum()/2
    measures = torch.cat([moments(v, f), area[None]])
    residual = (measures.detach().numpy()-target)/SCALE
    jac = torch.stack([torch.autograd.grad(y, x, retain_graph=True)[0]
                       for y in measures]).numpy()/SCALE[:, None]
    prediction, _, rank, singular = np.linalg.lstsq(jac, -residual, rcond=None)
    actual = [np.array(r["prediction"])-z for r in fitted["cases"] if r["method"] == "dcad"]
    assert rank == len(PARAM) and len(actual) == 2
    return dict(segments=n, vertices=len(v), triangles=len(f), target=target, residual=residual,
                measured=measures.detach().numpy(), jac=jac, rank=rank, singular=singular,
                linear_shift=prediction, actual_192_shifts=actual,
                difference=prediction-np.array(actual) if n == 192 else None)


if __name__ == "__main__":
    out = Path(sys.argv[1])
    fit = json.loads((out.parent/"window_fit98.json").read_text())
    metadata = environment()
    assert metadata["sha256"] == fit["environment"]["sha256"]
    rows = []
    for n in (192, 128, 256, 384):
        try:
            r = audit(fit, n)
            print(n, r["vertices"], r["linear_shift"], flush=True)
        except Exception as error:
            r = dict(segments=n, exception=repr(error))
            print(n, repr(error), flush=True)
        rows.append(r)
        data = dict(environment=metadata, parameters=PARAM, scale=SCALE, cases=rows)
        out.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(any("exception" in r for r in rows)))

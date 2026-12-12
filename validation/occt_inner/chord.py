"""Convex circular segments with one arc or a split at the rightmost point."""
import json
from pathlib import Path
import sys

import numpy as np
import torch

from mixed import trial
from mixed_integrals import parallel_body
from models import environment, serialize
from operations import attempt, LIMITS


def compare(kind, x, n):
    row = trial(kind, x, n)
    t = torch.tensor(x, requires_grad=True)
    y = parallel_body(kind, t)
    jac = np.stack([torch.autograd.grad(q, t, retain_graph=True)[0].numpy() for q in y])
    err = abs([row["volume"], row["area"]] / y.detach().numpy() - 1)
    row.update(analytic=y.detach().numpy(), analytic_jac=jac, reference_relative=err)
    row["ok"] &= err.max() < 1e-10
    g = row.get("grad", {})
    if "jac" in g:
        ge = abs(g["jac"]/jac-1)
        ce = max(np.max(abs(q["fd"]["occt"]/jac[:, q["i"]]-1)) for q in g["probes"])
        row.update(native_jac_relative=ge, max_occt_jac_relative=ce)
        row["ok"] &= ge.max() < .002 and ce < 1e-7
    return row


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    n = int(sys.argv[2])
    data = dict(environment=environment(), segments=n, limits=LIMITS, cases=[],
                parameters=["height", "fillet", "disk radius", "chord x"], metrics=["volume", "area"])
    for c in [3.5, -4.5, -9.5]:
        x = np.array([15., 2.5, 12., c])
        for kind in ["chord", "split_chord"]:
            row = attempt(lambda: compare(kind, x, n))
            row.update(kind=kind, x=x)
            print(kind, c, row["ok"], row.get("exception", ""), {k: v.get("exception", v["ok"])
                  for k, v in row.items() if isinstance(v, dict) and "ok" in v}, flush=True)
            data["cases"].append(row)
            dest.write_text(json.dumps(data, default=serialize, allow_nan=False, indent=2)+"\n")
    raise SystemExit(int(not all(q["ok"] for q in data["cases"])))

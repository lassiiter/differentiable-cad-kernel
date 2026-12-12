"""Compare the three public routes to a constant all-edge fillet."""
from pathlib import Path
import json
import sys

import dcad
import numpy as np
import torch

from bores import X, KEYS, trial
from bore_grad import metrics
from models import environment, serialize
from operations import attempt


def check(route, x, n):
    m = dcad.Model()
    h, r, b, cx, cy = [m.param(k, float(v)) for k, v in zip(KEYS, x)]
    base = m.sketch().rect(-24, -16, 48, 32).circle_hole(cx, cy, b).extrude(h)
    p = m.compile(getattr(base, route)(r))
    row = trial("plate", x, n, p)
    if row["ok"]:
        t = torch.tensor(x, requires_grad=True)
        v, f, _ = p(t, circle_segments=n, height_segments=2, mesh_dtype=torch.float64)
        values = metrics(v, f)
        row["values"] = values.detach().numpy()
        row["jac"] = np.stack([torch.autograd.grad(q, t, retain_graph=True)[0].numpy()
                               for q in values])
    return row


if __name__ == "__main__":
    n = 128
    data = dict(environment=environment(), parameters=KEYS, segments=n, cases=[])
    for route in ["fillet", "fillet_edges", "edge_blend"]:
        row = attempt(lambda: check(route, X, n))
        row.update(route=route)
        if row["ok"]:
            direct = data["cases"][0] if data["cases"] else row
            row["max_value_change"] = abs(row["values"]-direct["values"]).max()
            row["max_jac_change"] = abs(row["jac"]-direct["jac"]).max()
            row["ok"] = row["max_value_change"]<1e-9 and row["max_jac_change"]<1e-8
        print(route, row["ok"], row.get("exception", ""), row.get("step", {}).get("exception", ""))
        data["cases"].append(row)
    Path(sys.argv[1]).write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(q["ok"] for q in data["cases"])))

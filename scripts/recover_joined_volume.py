"""A controlled scalar inverse problem on the same retained plan for both losses."""

import argparse
import json
from pathlib import Path
import tempfile

import cadquery as cq
import torch

from check_bore_study import require
from probe_joined_solver import header
from time_joined_replay import inputs
from validate_drilled_rounds import occt
from validate_joined_bores import geometry
from validate_joined_torch import forward, part, reference, RES


def objective(p, q, x, n, mode):
    if mode == "continuous":
        return p.joined_volume(x, circle_segments=int(n), pre_captured=q)
    v, f, *_ = forward(p, x, q, n)
    a, b, c = (v[f.long()]-v.detach().mean(0)).unbind(dim=1)
    return (a*torch.linalg.cross(b, c)).sum()/6


def fit(row, p, base, target, mode, n, path):
    history = []
    q, values = base, row["x"].copy()
    for step in range(9):
        require(q.same_mesh_layout(base), "changed layout")
        x = torch.tensor(values, dtype=torch.float64, requires_grad=True)
        value = objective(p, q, x, n, mode)
        slope = torch.autograd.grad(value, x)[0][3].item()
        error = value.item()-target
        history.append([values[3], error, slope])
        if abs(error) < 1e-9 or step == 8:
            break
        values[3] = min(1.55, max(1.05, values[3]-error/slope))
        q = q.trial(values)
    path.write_bytes(q.export_step_bytes())
    expected = reference("all", values, row["shift"])["mm3"]
    shape = geometry(cq.importers.importStep(str(path)).val(), dict(row, x=values, expected=expected))
    return dict(history=history, step=shape, expected=expected)


def run(path):
    for row in inputs():
        if row["scope"] != "all":
            continue
        goal = row["x"].copy()
        goal[3] = 1.4
        shape = occt("all", goal, row["shift"])
        require(shape.isValid() and len(shape.Solids()) == 1, "target")
        target = shape.Volume(1e-10)
        for n in RES:
            p = part("all", row["x"], row["shift"])
            base = p.capture_joined(p.initial_theta(), circle_segments=int(n))
            result = {}
            for mode in ("continuous", "mesh"):
                try:
                    result[mode] = fit(row, p, base, target, mode, n, path)
                except Exception as exc:
                    result[mode] = dict(failure=repr(exc))
            yield dict(case=row, segments=n, target=target, result=result)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        data = dict(**header(), rows=list(run(Path(tmp)/"fit.step")))
    args.output.write_text(json.dumps(data, separators=(",", ":"), allow_nan=False)+"\n")
    for z in data["rows"]:
        for mode, r in z["result"].items():
            print(z["segments"], mode, r.get("failure", r.get("history", [None])[-1]))

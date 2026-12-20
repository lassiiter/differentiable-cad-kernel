"""Fit pose and dimensions from independently constructed OCCT seam vertices."""
import json
import sys

import solidgrad
import numpy as np
from scipy.optimize import least_squares
import torch

from axial_scale import OUT, geometry
from models import SCRATCH, environment, serialize
from multi_pose import build
from multi_revolve import profiles
from operations import attempt

NAMES = ["radius", "height", "yaw", "shift", "tilt"]
SCALE = [1.15, .7]
STARTS = [[6.75, 13., -31., -1., 36.], [11., 21., 40., 5., -20.]]
BOUNDS = [[5.5, 8., -75., -9., -65.], [14., 30., 75., 12., 65.]]


def points(shape):
    return np.array([v.toTuple() for v in shape.Vertices()])


def vertices(p, t):
    return p(t, circle_segments=32, height_segments=2, mesh_dtype=torch.float64)[0]


def fit(kind, start, target):
    m = solidgrad.Model()
    p = build(kind, False, [m.param(k, v) for k, v in zip(NAMES, start)]+SCALE, m)
    # Bind labels by matching an OCCT part at the starting guess.
    # Keep the same topological order for the target measurements.
    v = vertices(p, torch.tensor(start, dtype=torch.float64)).numpy()
    labels = points(build(kind, False, start+SCALE))
    d = np.linalg.norm(v[:, None]-labels, axis=2)
    ids = d.argmin(axis=0)
    assert max(d.min(axis=0)) < 1e-7 and len(np.unique(ids)) == len(target)
    history = []

    def residual(x):
        t = torch.tensor(x, dtype=torch.float64, requires_grad=True)
        return t, (vertices(p, t)[ids]-torch.tensor(target)).flatten()

    def fun(x):
        _, y = residual(x)
        history.append(dict(x=x.copy(), residual_mm=y.detach().numpy()))
        return history[-1]["residual_mm"]

    def jac(x):
        t, y = residual(x)
        return torch.stack([torch.autograd.grad(z, t, retain_graph=True)[0] for z in y]).numpy()

    opt = least_squares(fun, start, jac=jac, bounds=BOUNDS, x_scale="jac", max_nfev=50,
                        ftol=1e-12, xtol=1e-12, gtol=1e-12)
    return p, dict(x=opt.x, max_mm=max(abs(opt.fun)), rank=np.linalg.matrix_rank(opt.jac),
                   indices=ids, start_labels=labels, history=history, success=opt.success)


def score(kind, start, target, truth, shape, path):
    p, result = fit(kind, start, target)
    result["error"] = abs(result["x"]-truth)
    result["step"] = geometry(p, result["x"], path, shape)
    result["ok"] = (result["rank"] == len(NAMES) and result["success"]
                    and result["step"]["ok"] and max(result["error"]) < 1e-6
                    and result["max_mm"] < 1e-7)
    return result


def run(version):
    rows = []
    doc = dict(environment=environment(), names=NAMES, scale=SCALE, bounds=BOUNDS, rows=rows)
    SCRATCH.mkdir(parents=True, exist_ok=True)
    truth = [8.75, 17.25, 12., 2.1, 11.]
    for kind in profiles(*truth[:2]):
        shape = build(kind, False, truth+SCALE)
        target = points(shape)
        for start in STARTS:
            path = SCRATCH / f"multi_fit{version}_{len(rows)}.step"
            r = attempt(lambda: score(kind, start, target, truth, shape, path))
            print(kind, r["ok"], r.get("max_mm", r.get("exception")), flush=True)
            rows.append(dict(kind=kind, start=start, target=target, truth=truth, **r))
    (OUT/f"multi_fit{version}.json").write_text(
        json.dumps(doc, indent=2, allow_nan=False, default=serialize)+"\n")
    return all(r["ok"] for r in rows)


if __name__ == "__main__":
    raise SystemExit(int(not run(sys.argv[1])))

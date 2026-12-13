"""Recover six parameters from four labeled OCCT points on scaled circular stock."""
import json
import sys

import numpy as np
from scipy.optimize import least_squares
import torch

from axial_scale import CONFIGS, NAMES, OUT, geometry, program, reference
from models import SCRATCH, environment, serialize
from operations import attempt

# Uniform correspondence for 32 azimuths and two height intervals. The
# order is lower/upper disk center followed by lower/upper seam vertex.
LANDMARKS = {"cylinder": [96, 97, 0, 2], "frustum": [96, 97, 64, 0],
             "revolved": [0, 97, 1, 33]}
STARTS = [[4.5, 9., 1.6, .9, -1., -23.], [8., 19., .65, 1.7, 5., 56.]]
BOUNDS = [[3.1, 2., .2, .2, -10., -85.], [15., 32., 3., 3., 10., 85.]]


def observed(shape, axis):
    centers = [f.Center().toTuple() for f in shape.Faces() if f.geomType() == "PLANE"]
    seams = [v.toTuple() for v in shape.Vertices()]
    assert len(centers) == len(seams) == 2
    return np.vstack([sorted(points, key=lambda p: p[axis]) for points in (centers, seams)])


def fit(kind, axis, start, target):
    model = program(kind, axis, start)
    history = []

    def residual(x):
        z = torch.tensor(x, dtype=torch.float64, requires_grad=True)
        v, _, _ = model(z, circle_segments=32, height_segments=2, mesh_dtype=torch.float64)
        assert v.shape == (98, 3)
        return z, (v[LANDMARKS[kind]] - torch.tensor(target)).flatten()

    def fun(x):
        _, diff = residual(x)
        values = diff.detach().numpy()
        history.append(dict(x=x.copy(), residual_mm=values))
        return values

    def jac(x):
        z, diff = residual(x)
        return torch.stack([torch.autograd.grad(v, z, retain_graph=True)[0]
                            for v in diff]).numpy()

    opt = least_squares(fun, start, jac=jac, bounds=BOUNDS, x_scale="jac",
                        max_nfev=50, ftol=1e-12, xtol=1e-12, gtol=1e-12)
    return model, dict(x=opt.x, success=opt.success, message=opt.message, history=history,
                       max_mm=abs(opt.fun).max(), rank=np.linalg.matrix_rank(opt.jac))


def trial(kind, axis, start, target, truth, shape, path):
    model, result = fit(kind, axis, start, target)
    result["error"] = abs(result["x"]-truth)
    result["step"] = geometry(model, result["x"], path, shape)
    result["ok"] = result["success"] and result["rank"] == 6 and result["max_mm"] < 1e-7 \
        and max(result["error"]) < 1e-6 and result["step"]["ok"]
    return result


def run(version):
    SCRATCH.mkdir(parents=True, exist_ok=True)
    rows = []
    data = dict(environment=environment(), names=NAMES, landmarks=LANDMARKS,
                bounds=BOUNDS, rows=rows)
    for kind in LANDMARKS:
        for axis, radial, axial in CONFIGS:
            truth = np.array([6.25, 15.5, radial, axial, 2.75, 17.])
            shape = reference(kind, axis, truth)
            target = observed(shape, axis)
            for start in STARTS:
                path = SCRATCH / f"scale_fit{version}_{len(rows)}.step"
                result = attempt(lambda: trial(kind, axis, start, target, truth, shape, path))
                rows.append(dict(kind=kind, axis=axis, truth=truth, start=start,
                                 target=target, **result))
                print(kind, axis, result["ok"], result.get("max_mm", result.get("exception")))
    (OUT / f"scale_fit{version}.json").write_text(
        json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    return all(r["ok"] for r in rows)


if __name__ == "__main__":
    raise SystemExit(int(not run(sys.argv[1])))

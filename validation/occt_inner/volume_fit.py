"""Recover four dimensions and pose coordinates from unlabelled OCCT mass properties."""
import json
import sys

import solidgrad
import numpy as np
from scipy.optimize import least_squares
import torch

from axial_scale import OUT, geometry
from models import SCRATCH, environment, exact, moments, serialize
from multi_pose import build
from multi_revolve import profiles
from operations import attempt

NAMES = ["radius", "height", "shift", "tilt"]
STARTS = [[6.75, 13., -1., 36.], [11., 21., 5., -20.]]
BOUNDS = [[5.5, 8., -9., -65.], [14., 30., 12., 65.]]
UNITS = [1000., 10., 10., 10.]
N = 128


def design(x):
    r, h, dx, tilt = x
    return [r, h, 0., dx, tilt, 1.15, .7]


def solve(kind, start, target, correct):
    m = solidgrad.Model()
    p = build(kind, False, design([m.param(k, v) for k, v in zip(NAMES, start)]), m)
    history = []
    phi = 2*np.pi/N
    # Every section is an aligned regular polygon or an annulus between
    # two such polygons. Only volume needs an angular correction.
    factor = phi/np.sin(phi) if correct else 1.
    units = torch.tensor(UNITS, dtype=torch.float64)
    scales = torch.tensor([factor, 1., 1., 1.], dtype=torch.float64)

    def prediction(x):
        t = torch.tensor(x, dtype=torch.float64, requires_grad=True)
        v, f, _ = p(t, circle_segments=N, height_segments=2, mesh_dtype=torch.float64)
        return t, (moments(v, f)[:4]*scales - torch.tensor(target))/units

    def fun(x):
        _, y = prediction(x)
        history.append(dict(x=x.copy(), residual=y.detach().numpy()))
        return history[-1]["residual"]

    def jac(x):
        t, y = prediction(x)
        return torch.stack([torch.autograd.grad(z, t, retain_graph=True)[0] for z in y]).numpy()

    sol = least_squares(fun, start, jac=jac, bounds=BOUNDS, x_scale="jac",
                        max_nfev=50, ftol=1e-12, xtol=1e-12, gtol=1e-12)
    return p, dict(x=sol.x, success=sol.success, max_residual=max(abs(sol.fun)),
                   rank=np.linalg.matrix_rank(sol.jac), history=history, factor=factor)


def trial(kind, start, target, correct, truth, shape, path):
    p, result = solve(kind, start, target, correct)
    result["error"] = abs(result["x"]-truth)
    result["step"] = geometry(p, result["x"], path, shape)
    result["ok"] = (result["success"] and result["rank"] == len(NAMES)
                    and max(result["error"]) < 1e-6 and result["step"]["ok"]
                    and result["max_residual"] < 1e-8)
    return result


def run(version):
    SCRATCH.mkdir(parents=True, exist_ok=True)
    truth = [8.75, 17.25, 2.1, 11.]
    rows = []
    doc = dict(environment=environment(), names=NAMES, bounds=BOUNDS, units=UNITS,
               segments=N, rows=rows)
    for kind in profiles(*truth[:2]):
        shape = build(kind, False, design(truth))
        target = exact(shape)[:4]
        for start in STARTS:
            for correct in [False, True]:
                path = SCRATCH / f"volume_fit{version}_{len(rows)}.step"
                result = attempt(lambda: trial(kind, start, target, correct, truth, shape, path))
                rows.append(dict(kind=kind, truth=truth, start=start, target=target,
                                 corrected=correct, **result))
                print(kind, correct, result["ok"], result.get("max_residual", result.get("exception")))
    (OUT/f"volume_fit{version}.json").write_text(
        json.dumps(doc, default=serialize, allow_nan=False, indent=2)+"\n")
    return all(r["ok"] for r in rows if r["corrected"])


if __name__ == "__main__":
    raise SystemExit(int(not run(sys.argv[1])))

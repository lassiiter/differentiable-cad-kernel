"""Fit volume, area and three centroid coordinates measured independently by OCCT."""
from pathlib import Path
import json
import sys

import numpy as np
from scipy.optimize import least_squares
import torch

from arc_span import NAMES, make
from bore_grad import metrics
from models import SCRATCH, environment, serialize
from operations import attempt, step_check

BOUNDS = [[5., 80., 6.], [16., 305., 20.]]
SCALE = np.array([2000., 1000., 5., 5., 5.])
STARTS = [[7.3, 131., 15.3], [12.1, 266., 9.7]]
N = 512


def observe(x):
    s = make(None, x, False)
    return np.array([s.Volume(), s.Area(), *s.Center().toTuple()])


def solve(start, target, method):
    program = make(None, start, True) if method == "dcad" else None
    trace = []

    def residual(x):
        entry = dict(x=x.copy())
        if program is None:
            y = observe(x)
        else:
            t = torch.tensor(x, requires_grad=True)
            v, f, _ = program(t, circle_segments=N, height_segments=2, mesh_dtype=torch.float64)
            m = metrics(v, f)
            y = m.detach().numpy()
            jac = np.stack([torch.autograd.grad(q, t, retain_graph=True)[0].numpy() for q in m])
            entry.update(vertices=len(v), triangles=len(f), jac=jac)
        trace.append(dict(**entry, y=y))
        return (y-target)/SCALE

    def derivative(x):
        if not trace or not np.array_equal(x, trace[-1]["x"]):
            residual(x)
        return trace[-1]["jac"]/SCALE[:, None]

    fit = least_squares(residual, start, jac=derivative if program is not None else "3-point",
                        x_scale="jac", bounds=BOUNDS, max_nfev=45,
                        ftol=1e-12, xtol=1e-12, gtol=1e-12)
    return dict(trace=trace, prediction=fit.x, scaled_residual=fit.fun, nfev=fit.nfev,
                singular_values=np.linalg.svd(fit.jac, compute_uv=False),
                success=fit.success, reason=fit.message)


if __name__ == "__main__":
    out = Path(sys.argv[1])
    withheld = np.array([9.6, 204.7, 12.7])
    target = observe(withheld)
    limits = np.array([.001, .003, .001])
    data = dict(environment=environment(), withheld=withheld, observations=target, scale=SCALE,
                metrics=["volume", "area", "cx", "cy", "cz"], parameters=NAMES,
                limits=limits, bounds=BOUNDS, segments=N, cases=[])
    for i, start in enumerate(STARTS):
        for method in ("dcad", "occt"):
            def trial():
                row = solve(start, target, method)
                z = row["prediction"]
                path = SCRATCH/f"{out.stem}_{i}_{method}.step"
                step = step_check(make(None, start, True), z, path, make(None, z, False))
                error = abs(z-withheld)
                recovered = np.all(error < (limits if method == "dcad" else 1e-7))
                return dict(**row, step=step, error=error, exact_residual=observe(z)-target,
                            ok=row["success"] and step["ok"] and recovered)
            row = attempt(trial)
            row.update(method=method, start=start)
            data["cases"].append(row)
            print(i, method, row["ok"], row.get("error"), row.get("exception"))
            out.write_text(json.dumps(data, default=serialize, indent=2, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"])))

"""Fit a filleted plate and offset through-hole to independently measured integral properties."""
import json
from pathlib import Path
import sys
import time

import numpy as np
from scipy.optimize import least_squares
import torch

from bores import program, reference, trial, KEYS
from bore_grad import metrics
from models import environment, serialize

KIND = "plate"
BOUNDS = ([9., .6, 2., -12., -5.], [18., 2.9, 5., 11., 5.])
STARTS = [[10., 1., 2.8, 5., -3.], [16.2, 2.65, 4.9, -10., 4.6]]
SCALES = np.array([15000., 4000., 1., 1., 10.])
LIMITS = np.array([.002, .02, .01, .025, .025])


def observe(x):
    solid = reference(KIND, x)
    return np.array([solid.Volume(), solid.Area(), *solid.Center().toTuple()])


def solve(start, observations, method, n):
    p = program(KIND, start) if method == "dcad" else None
    trace = []

    def fun(x):
        row = dict(x=x.copy())
        if p is None:
            y = observe(x)
        else:
            t = torch.tensor(x, requires_grad=True)
            v, f, _ = p(t, circle_segments=n, mesh_dtype=torch.float64)
            values = metrics(v, f)
            y = values.detach().numpy()
            jac = np.stack([torch.autograd.grad(q, t, retain_graph=True)[0].numpy() for q in values])
            row.update(jac=jac, vertices=len(v), triangles=len(f))
        trace.append(dict(**row, y=y))
        return (y-observations)/SCALES

    def jacobian(x):
        if not trace or not np.array_equal(trace[-1]["x"], x):
            fun(x)
        return trace[-1]["jac"]/SCALES[:, None]

    begin = time.perf_counter()
    fit = least_squares(fun, start, bounds=BOUNDS, jac=jacobian if p else "3-point", x_scale="jac",
                        max_nfev=35, ftol=1e-12, xtol=1e-12, gtol=1e-12)
    return dict(method=method, start=start, prediction=fit.x.copy(), residual=fit.fun,
                calls=trace, nfev=fit.nfev, seconds=time.perf_counter()-begin,
                singular_values=np.linalg.svd(fit.jac, compute_uv=False),
                success=fit.success, status=fit.message)


def study(output, n):
    withheld = np.array([13.6, 2.15, 4.4, -6.3, 3.15])
    target = observe(withheld)
    data = dict(environment=environment(), kind=KIND, segments=n, bounds=BOUNDS, steps=35,
                withheld=withheld, scales=SCALES, limits=LIMITS, target=target,
                metrics=["volume_mm3", "area_mm2", "cx_mm", "cy_mm", "cz_mm"],
                parameters=KEYS, results=[])
    for start in STARTS:
        for method in ["dcad", "occt"]:
            row = dict(start=start, method=method)
            try:
                row.update(solve(start, target, method, n))
                x = row["prediction"]
                error = abs(x-withheld)
                row.update(error=error, occt_relative=abs(observe(x)/target-1),
                           ok=row["success"] and (error <= LIMITS).all())
                if method == "dcad":
                    compiled = program(KIND, start)
                    for name, val in [("fit", x), ("edit", x*[.85, 1.2, .9, -.8, -1.1])]:
                        result = trial(KIND, val, n, compiled)
                        row[name] = result
                        row["ok"] &= result["ok"]
            except Exception as exc:
                row.update(ok=False, exception=repr(exc))
            data["results"].append(row)
            print(start, method, row["ok"], row.get("prediction"), row.get("exception", ""), flush=True)
            output.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    return int(not all(row["ok"] for row in data["results"]))


if __name__ == "__main__":
    if "--boolean" in sys.argv[3:]:
        KIND = "boolean"
    raise SystemExit(study(Path(sys.argv[1]), int(sys.argv[2])))

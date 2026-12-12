"""Fit a filleted half-disk to independently measured integral properties."""
import json
from pathlib import Path
import sys
import time

import numpy as np
from scipy.optimize import least_squares
import torch

from mixed import program, reference, metrics
from models import SCRATCH, environment, exact, moments, serialize
from operations import step_check

KIND = "half_disk"
BOUNDS = ([10., .8, 8.], [28., 3.8, 20.])
STARTS = [[12., 1.4, 9.5], [22., 3.6, 16.8]]
SCALES = np.array([5000., 2000., 10.])
LIMITS = np.array([.01, .025, .01])


def observe(x):
    solid = reference(KIND, x)
    return np.array([solid.Volume(), solid.Area(), exact(solid)[3]])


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
            values = torch.cat([metrics(v, f), moments(v, f)[3:4]])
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
    withheld = np.array([17.2, 2.1, 13.5])
    target = observe(withheld)
    data = dict(environment=environment(), segments=n, bounds=BOUNDS, steps=35,
                withheld=withheld, scales=SCALES, limits=LIMITS, target=target,
                metrics=["volume_mm3", "area_mm2", "center_z_mm"],
                parameters=["height", "blend_radius", "profile_radius"], results=[])
    for i, start in enumerate(STARTS):
        for method in ["dcad", "occt"]:
            row = dict(start=start, method=method)
            try:
                row.update(solve(start, target, method, n))
                x = row["prediction"]
                error = abs(x-withheld)
                row.update(error=error, occt_relative=abs(observe(x)/target-1),
                           ok=row["success"] and (error <= LIMITS).all())
                if method == "dcad":
                    p = program(KIND, start)
                    for name, val in [("fit", x), ("edit", x*[.85, 1.2, 1.15])]:
                        path = SCRATCH/f"mixed_{n}_{name}_{i}.step"
                        result = step_check(p, val, path, reference(KIND, val))
                        row[name] = dict(x=val, step=result)
                        row["ok"] &= result["ok"]
            except Exception as exc:
                row.update(ok=False, exception=repr(exc))
            data["results"].append(row)
            print(start, method, row["ok"], row.get("prediction"), row.get("exception", ""), flush=True)
            output.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    return int(not all(row["ok"] for row in data["results"]))


if __name__ == "__main__":
    raise SystemExit(study(Path(sys.argv[1]), int(sys.argv[2])))

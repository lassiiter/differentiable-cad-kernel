"""Bounded recovery of a six-parameter blind recess from mass properties."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import least_squares
import torch

from models import environment, exact, moments, serialize
from operations import attempt
from pocket_grad import program, reference
from pocket_limits import compare

BOUNDS = ([11., 4., 3.5, -10., -4., .5], [17., 8., 8., 8., 4., 1.5])
STARTS = [[11.5, 4.3, 4., 4., -2., .65], [15., 7.5, 7.4, -9., 3.8, 1.45]]
SCALE = np.array([15000., 1., 1., 10., 200., 5., 3., 100., 3., 10., 5000.])
LIMIT = np.array([.005, .03, .05, .03, .03, .02])


def observe(x):
    ref = reference("top", x)
    return np.r_[exact(ref), ref.Area()]


def solve(start, observations, method):
    p = program("top", start) if method == "dcad" else None
    row = solve_model(p,start,observations,observe,BOUNDS,128)
    row["method"] = method
    if p is not None:
        x = row["prediction"]
        row["geometry"] = compare("top", x, 2*min(x[1]-x[-1], x[2]/2-x[-1]))
        row["ok"] &= row["geometry"]["ok"]
    return row


def solve_model(p, start, observations, reference_at, bounds, segments, *, measurement=None, scale=SCALE):
    trace = []

    def fun(x):
        row = dict(x=x.copy())
        if p is None:
            y = reference_at(x)
        else:
            t = torch.tensor(x, requires_grad=True)
            if measurement is None:
                v, f, _ = p(t, circle_segments=segments, height_segments=2, mesh_dtype=torch.float64)
                a, b, c = v[f.long()].unbind(1)
                area = .5*torch.linalg.vector_norm(torch.linalg.cross(b-a, c-a), dim=1).sum()
                obs = torch.cat([moments(v, f), area[None]])
            else:
                obs = measurement(p, t, segments)
            y = obs.detach().numpy()
            row["jac"] = torch.stack([torch.autograd.grad(q, t, retain_graph=True)[0]
                                       for q in obs]).numpy()
        trace.append(dict(**row, y=y))
        return (y-observations)/scale

    def jac(x):
        if not trace or not np.array_equal(trace[-1]["x"], x):
            fun(x)
        return trace[-1]["jac"]/scale[:, None]

    fit = least_squares(fun, start, bounds=bounds, x_scale="jac", jac=jac if p else "3-point",
                        max_nfev=35, ftol=1e-12, gtol=1e-12, xtol=1e-12)
    row = dict(calls=trace, status=fit.message, nfev=fit.nfev, prediction=fit.x,
               spectrum=np.linalg.svd(fit.jac, compute_uv=False), residual=fit.fun, ok=fit.success)
    return row


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    withheld = np.array([13.2, 5.65, 5.8, -5.25, 2.15, 1.2])
    target = observe(withheld)
    data = dict(environment=environment(), segments=128, parameters=["h", "radius", "depth",
                "cx", "cy", "fillet"], outputs=["volume", "cx", "cy", "cz", "xx", "xy", "xz",
                "yy", "yz", "zz", "area"], starts=STARTS, bounds=BOUNDS, scale=SCALE,
                limits_mm=LIMIT, withheld=withheld, target=target, results=[])
    for start in STARTS:
        for method in ["dcad", "occt"]:
            row = attempt(lambda: solve(start, target, method))
            row.update(start=start, method=method)
            if "prediction" in row:
                error = abs(row["prediction"]-withheld)
                row["error_mm"] = error
                row["ok"] &= bool((error<=LIMIT).all())
            data["results"].append(row)
            print(start, method, row["ok"], row.get("prediction"), row.get("exception", ""), flush=True)
            dest.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["results"])))

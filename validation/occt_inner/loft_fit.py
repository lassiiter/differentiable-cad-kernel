"""Recover the shoulder dimensions from four OCCT mass properties on CPU."""

import json
import time

import numpy as np
from scipy.optimize import least_squares

from loft import program, reference
from models import SCRATCH, environment, exact, measure, serialize
from operations import step_check

N = 32
SEGMENTS = 32
IDS = [0, 3, 4, 7]
SCALES = np.array([1e6, 100., 1000., 1000.])
BOUNDS = ([100., 25., .3], [300., 60., 1.2])
STARTS = [[135., 32., .85], [265., 54., .4], [162., 57., .75]]


def fit(observed, start, backend):
    p = program(start, N) if backend == "dcad" else None
    log = []
    def fun(x):
        if p is not None:
            obs, jac = measure(p, x, SEGMENTS, True)
            log.append(dict(x=x.copy(), matrix=jac[IDS], measurements=obs[IDS]))
        else:
            obs = exact(reference(x, N)[0])
            log.append(dict(x=x.copy(), measurements=obs[IDS]))
        return (obs[IDS]-observed)/SCALES

    def gradient(x):
        if not log or not np.array_equal(log[-1]["x"], x):
            fun(x)
        return log[-1]["matrix"]/SCALES[:, None]

    begin = time.perf_counter()
    result = least_squares(fun, start, jac=gradient if p is not None else "3-point", bounds=BOUNDS,
                           x_scale="jac", max_nfev=40, ftol=1e-12, xtol=1e-12, gtol=1e-12)
    return dict(backend=backend, start=start, prediction=result.x, residual=result.fun,
                success=result.success, status=result.message, nfev=result.nfev,
                seconds=time.perf_counter()-begin, calls=log)


def main():
    SCRATCH.mkdir(exist_ok=True, parents=True)
    truth = np.array([200., 48., .6])
    target = reference(truth, N)[0]
    obs = exact(target)[IDS]
    limits = [.1, .1, .002]
    data = dict(environment=environment(), observables=["V", "cz", "xx", "yy"], target=obs,
                bounds=BOUNDS, scales=SCALES, segments=SEGMENTS, points=N,
                limits=limits, withheld_parameters=truth, results=[])
    for i, start in enumerate(STARTS):
        for backend in ["dcad", "occt"]:
            try:
                r = fit(obs, start, backend)
                x = r["prediction"]
                fitted = reference(x, N)[0]
                err = abs(x-truth)
                r.update(errors=err, relative_volume_error=abs(fitted.Volume()/target.Volume()-1),
                         ok=bool(r["success"] and (err <= limits).all()))
                if backend == "dcad":
                    p = program(start, N)
                    r["step"] = step_check(p, x, SCRATCH/f"shoulder{i}.step", fitted)
                    r["ok"] &= r["step"]["ok"]
            except Exception as exc:
                r = dict(backend=backend, start=start, ok=False, exception=repr(exc))
            print(i, backend, r["ok"], r.get("prediction", r.get("exception")), flush=True)
            data["results"].append(r)
            (SCRATCH/"loft_fit.json").write_text(json.dumps(data, indent=2, default=serialize,
                                                             allow_nan=False)+"\n", encoding="utf8")
    assert all(row["ok"] for row in data["results"])


if __name__ == "__main__":
    main()

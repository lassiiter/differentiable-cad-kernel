"""Inverse mass-property experiment. No target dimensions enter the solvers."""

import json

import solidgrad
import numpy as np
import torch
from scipy.optimize import least_squares

from models import (BOUNDS, LABELS, OUT, SCRATCH, TARGETS, UNITS, environment,
                    exact, measure, moments, native, reference, serialize)

# Same fractions of the full parameter domain for every instance.
STARTS = [[.18, .75, .30, .80, .20], [.84, .26, .78, .15, .70], [.55, .55, .55, .55, .55]]
LIMITS = dict(parameter_mm_or_deg=.01, volume_rel=1e-4, center_mm=.005, covariance_mm2=.05)
ADAM = dict(lr=.25, circle_segments=96, allow_topology_change=False)
STEPS = 600
TOL = 1e-14


def solve(case, program, start, observation, method, steps=STEPS):
    bounds = np.array(list(BOUNDS[case].values())).T
    if method == "adam96":
        goal, scale = map(torch.from_numpy, (observation, UNITS))

        def loss(v, f, meta):
            return (((moments(v, f) - goal) / scale) ** 2).sum()

        fit = solidgrad.TrustRegionAdam(program, **ADAM).optimize(
            torch.from_numpy(start), loss, steps=steps, tol=TOL)
        return fit.best_theta.numpy(), dict(
            best_loss=fit.best_loss, steps=len(fit.history), backtracks=fit.total_backtracks,
            topology_transitions=fit.topology_transitions, last=fit.theta.numpy(),
            trace=[[s.step, s.loss, s.grad_norm, s.backtracks, s.theta] for s in fit.history
                   if s.step % 50 == 0 or s is fit.history[-1]])

    trace = []
    if method == "occt":
        def residual(x):
            return (exact(reference(case, x)) - observation) / UNITS

        jac = "3-point"
    else:
        segments = int(method.removeprefix("dcad"))

        def residual(x):
            return (measure(program, x, segments) - observation) / UNITS

        def jac(x):
            return measure(program, x, segments, True)[1] / UNITS[:, None]

    def record(x):
        trace.append(x.copy())

    fit = least_squares(residual, start, jac=jac, method="trf", bounds=bounds,
                        xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=100, callback=record)
    return fit.x, dict(status=fit.status, nfev=fit.nfev, njev=fit.njev, best_loss=2 * fit.cost,
                       singular_values=np.linalg.svd(fit.jac, compute_uv=False), trace=trace)


def score(case, estimate, truth, obs):
    pred = exact(reference(case, estimate))
    error = dict(parameter_mm_or_deg=max(abs(estimate - truth)),
                 volume_rel=abs(pred[0] / obs[0] - 1), center_mm=np.linalg.norm(pred[1:4] - obs[1:4]),
                 covariance_mm2=max(abs(pred[4:] - obs[4:])))
    return dict(error=error, ok=all(v <= LIMITS[k] for k, v in error.items()),
                estimate=estimate, occt_at_estimate=pred, parameter_delta=estimate - truth)


def main():
    SCRATCH.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    data = dict(environment=environment(), limits=LIMITS, observables=LABELS,
                units=UNITS, bounds=BOUNDS, start_fractions=STARTS,
                adam=dict(**ADAM, steps=STEPS, tol=TOL), runs=[])
    for case, targets in TARGETS.items():
        program = native(case)
        bounds = np.array(list(BOUNDS[case].values()))
        methods = ["occt", "dcad96", "adam96"]
        if case == "round":
            methods.append("dcad384")
        for index, truth in enumerate(targets):
            obs = exact(reference(case, truth))
            for n, frac in enumerate(STARTS):
                x0 = bounds[:, 0] + np.array(frac[:len(bounds)]) * np.ptp(bounds, axis=1)
                for method in methods:
                    row = dict(name=f"{case}_{index}", truth=truth, observation=obs, start=n,
                               initial=x0, method=method, ok=False)
                    try:
                        x, info = solve(case, program, x0.copy(), obs.copy(), method)
                        row.update(info, **score(case, x, truth, obs))
                        print(row["name"], n, method, row["ok"], row["error"]["parameter_mm_or_deg"],
                              info.get("backtracks", ""), flush=True)
                    except (solidgrad.SolidGradError, ValueError, RuntimeError) as exc:
                        row["exception"] = repr(exc)
                        print(row["name"], n, method, repr(exc), flush=True)
                    data["runs"].append(row)
                (SCRATCH / "progress.json").write_text(
                    json.dumps(data, default=serialize, allow_nan=False), encoding="utf8")
    (OUT / "recovery.json").write_text(
        json.dumps(data, default=serialize, allow_nan=False, indent=2) + "\n", encoding="utf8")


if __name__ == "__main__":
    main()

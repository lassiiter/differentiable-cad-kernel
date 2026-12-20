"""Helical tube recovery from four OCCT measurements with a smooth FD control."""

import json
from time import perf_counter

import cadquery as cq
import solidgrad
import numpy as np
from scipy.optimize import least_squares
import torch

from models import SCRATCH, UNITS, environment, exact, moments, serialize
from operations import reference
from tube import smooth

STARTS = [[.7, 10., 9., 1.84], [1.35, 6.5, 15., 2.16], [1.25, 9.5, 17., 1.92]]
BOUNDS = ([.4, 4., 8., 1.75], [1.5, 13., 18., 2.25])
SCALES = np.array([500., 5., 10., 100.])
LIMITS = np.array([.002, .005, .005, .0001])
SEGMENTS = 96


def select(a):
    return [a[0], a[1], a[3], a[4]+a[7]]


def model(start):
    m = solidgrad.Model()
    r, radius, h, t = [m.param(k, v) for k, v in zip(["r", "R", "height", "turns"], start)]
    return m.compile(m.sweep_helix(r, radius, 0., h, t, profile_segments=6, path_segments=16))


def fit(observed, start, backend):
    p = model(start) if backend != "smooth_fd" else None
    log = []

    def evaluate(x):
        row = dict(x=x.copy())
        if p is None:
            value = np.array(select(smooth(np.insert(x, 2, 0.))))
        else:
            z = torch.tensor(x, dtype=torch.float64, requires_grad=True)
            v, f, _ = p(z, circle_segments=SEGMENTS)
            metrics = select(moments(v, f))
            if backend == "dcad_extrapolated":
                # Cancel the leading O(h^2) chord error. Both meshes and
                # their autograd graphs are regenerated at the trial x.
                a, b, _ = p(z, circle_segments=SEGMENTS//2)
                low = select(moments(a, b))
                row.update(coarse_vertices=len(a), coarse=torch.stack(low).detach().numpy(),
                           fine=torch.stack(metrics).detach().numpy())
                metrics = [(4*y-c)/3 for y, c in zip(metrics, low)]
            value = torch.stack(metrics).detach().numpy()
            row.update(vertices=len(v), jac=np.stack([
                torch.autograd.grad(a, z, retain_graph=True)[0].numpy() for a in metrics]))
        row.update(measurements=value)
        log.append(row)
        return (value-observed)/SCALES

    def gradient(x):
        if not log or not np.array_equal(log[-1]["x"], x):
            evaluate(x)
        return log[-1]["jac"]/SCALES[:, None]

    begin = perf_counter()
    result = least_squares(evaluate, start, jac=gradient if p else "3-point",
                           bounds=BOUNDS, x_scale="jac", max_nfev=30,
                           ftol=1e-11, xtol=1e-11, gtol=1e-11)
    return dict(backend=backend, start=start, prediction=result.x, residual=result.fun,
                seconds=perf_counter()-begin, calls=log, nfev=result.nfev,
                success=result.success, message=result.message)


def exchange(p, x, name):
    path = p.export_step(x, SCRATCH/f"{name}.step")
    body = cq.importers.importStep(str(path)).val()
    valid = body.isValid() and len(body.Solids()) == len(body.Shells()) == 1
    box = body.BoundingBox()
    bounds = np.array([box.xmin, box.ymin, box.zmin, box.xmax, box.ymax, box.zmax])
    r, radius, height, turns = x
    assert turns >= 1 and height > 0
    # Full turn includes all four radial extrema. Vertical half-width
    # is the norm of the projection of z onto a section times r.
    run = 2*np.pi*turns*radius
    dz = r*run/np.hypot(run, height)
    b = r+radius
    expected = np.array([-b, -b, -dz, b, b, height+dz])
    target = smooth(np.insert(x, 2, 0.))
    measured = exact(body)
    error = max(abs(bounds-expected))
    scaled = max(abs(measured-target)/UNITS)
    return dict(x=x, valid=valid, bounds=bounds, expected_bounds=expected, bounds_error=error,
                moments=measured, smooth=target, max_scaled=scaled,
                ok=bool(valid and error < 1e-5 and scaled < 1e-8))


def main():
    SCRATCH.mkdir(exist_ok=True, parents=True)
    target = reference("SweepHelix", 1.)
    observed = np.array(select(exact(target)))
    truth = np.array([1., 8., 12., 2.])
    data = dict(environment=environment(), withheld_parameters=truth, observations=observed,
                parameters=["r", "R", "height", "turns"], measurements=["V", "cx", "cz", "xx+yy"],
                bounds=BOUNDS, scales=SCALES, limits=LIMITS, segments=SEGMENTS, trials=[])
    for i, start in enumerate(STARTS):
        for backend in ("smooth_fd", "dcad", "dcad_extrapolated"):
            result = fit(observed, start, backend)
            errors = abs(result["prediction"]-truth)
            result.update(errors=errors, ok=bool(result["success"] and (errors <= LIMITS).all()))
            if backend != "smooth_fd":
                p = model(start)
                x = result["prediction"]
                step = exchange(p, x, f"{backend}{i}")
                edit = exchange(p, x*np.array([1.2, .9, 1.1, .875]), f"{backend}{i}_edit")
                rel = abs(step["moments"][0]/target.Volume()-1)
                result.update(step=step, edited=edit, step_volume_error=rel,
                              ok=bool(result["ok"] and step["ok"] and edit["ok"] and rel < .002))
            data["trials"].append(result)
            print(i, backend, result["ok"], result["prediction"], result["nfev"], flush=True)
            (SCRATCH/"helix_fit.json").write_text(json.dumps(
                data, indent=2, default=serialize, allow_nan=False)+"\n", encoding="utf8")
    assert all(r["ok"] for r in data["trials"])


if __name__ == "__main__":
    main()

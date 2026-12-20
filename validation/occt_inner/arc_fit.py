"""Recover extrusion height and fillet radius from two OCCT observables."""
import json
from pathlib import Path
import sys
import time

import solidgrad
import numpy as np
from scipy.optimize import least_squares
import torch

from arc_blend import POINTS, ENDS, CENTERS, reference
from models import SCRATCH, environment, moments, serialize
from operations import step_check

STARTS = [[12., 1.5], [26., 5.3]]
BOUNDS = ([11.5, .9], [30., 5.5])
SCALES = np.array([1e5, 2e4])
SEG = 128


def program(start):
    m = solidgrad.Model()
    h = m.param("height", start[0])
    r = m.param("radius", start[1])
    sk = m.sketch().move_to(*POINTS[0])
    for end, center in zip(ENDS, CENTERS):
        sk = sk.arc_to(*end, center=tuple(center))
    return m.compile(sk.extrude(h).fillet(r))


def observe(ref):
    return np.array([ref.Volume(), ref.Area()])


def solve(start, measurements, method):
    p = program(start) if method == "dcad" else None
    calls = []

    def fun(x):
        record = dict(x=x.copy())
        if p is None:
            obs = observe(reference(x))
        else:
            t = torch.tensor(x, dtype=torch.float64, requires_grad=True)
            v, f, _ = p(t, circle_segments=SEG, mesh_dtype=torch.float64)
            a, b, c = v[f.long()].unbind(1)
            volume = moments(v, f)[0]
            area = torch.linalg.cross(b-a, c-a).norm(dim=1).sum()/2
            obs = np.array([volume.item(), area.item()])
            record.update(vertices=len(v), triangles=len(f),
                          jac=np.stack([torch.autograd.grad(o, t, retain_graph=True)[0].numpy()
                                        for o in (volume, area)]))
        record["observed"] = obs
        calls.append(record)
        return (obs-measurements)/SCALES

    def jac(x):
        if not calls or not np.array_equal(x, calls[-1]["x"]):
            fun(x)
        return calls[-1]["jac"]/SCALES[:, None]

    begin = time.perf_counter()
    result = least_squares(fun, start, jac=jac if p else "3-point", bounds=BOUNDS, x_scale="jac",
                           max_nfev=30, ftol=1e-12, xtol=1e-12, gtol=1e-12)
    return dict(method=method, start=start, prediction=result.x.copy(), calls=calls,
                nfev=result.nfev, seconds=time.perf_counter()-begin, residual=result.fun,
                success=result.success, status=result.message, singular_values=np.linalg.svd(
                    result.jac, compute_uv=False))


def main(output):
    held_out = np.array([18.6, 3.4])
    target = observe(reference(held_out))
    limits = [.01, .02]
    data = dict(environment=environment(), segments=SEG, bounds=BOUNDS, scales=SCALES,
                withheld=held_out, observables=["volume_mm3", "area_mm2"], target=target,
                limits_mm=limits, results=[])
    for i, start in enumerate(STARTS):
        for method in ["dcad", "occt"]:
            try:
                row = solve(start, target, method)
                x = row["prediction"]
                ref = reference(x)
                errors = abs(x-held_out)
                row.update(errors=errors, occt_relative=abs(observe(ref)/target-1),
                           ok=row["success"] and (errors <= limits).all())
                if method == "dcad":
                    p = program(start)
                    row["step"] = step_check(p, x, SCRATCH/f"arc_fit_{i}.step", ref)
                    edit = x*np.array([1.12, .8])
                    row["edit"] = dict(x=edit, step=step_check(
                        p, edit, SCRATCH/f"arc_edit_{i}.step", reference(edit)))
                    row["ok"] = row["ok"] and row["step"]["ok"] and row["edit"]["step"]["ok"]
            except Exception as exc:
                row = dict(method=method, start=start, ok=False, exception=repr(exc))
            print(method, start, row["ok"], row.get("prediction", row.get("exception")), flush=True)
            data["results"].append(row)
            output.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    return int(not all(r["ok"] for r in data["results"]))


if __name__ == "__main__":
    raise SystemExit(main(Path(sys.argv[1])))

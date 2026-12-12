"""Recover a roof and opening from seven OCCT integrals. CPU only."""
from pathlib import Path
from subprocess import check_output
import json

import numpy as np
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps

from trim_roof import build
from rational_reference import OUT

EXE = Path("target/occt_inner/roof_fit144.exe")
SCALE = np.array([1., 6., 5., 4., 36., 25., 16.])
STARTS = [[-.2, 3.3, 2.8, 4.8, 4.4], [1., 1.7, 2.2, 5.3, 5.6]]


def measure(p):
    body = build("rect", *p)
    assert body.isValid() and len(body.Solids()) == 1
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(body.wrapped, props, 1.e-10)
    v = props.Mass()
    center = np.array(props.CentreOfMass().Coord())-[6., 5., 4.]
    inertia = props.MatrixOfInertia()
    diag = np.array([inertia.Value(i, i) for i in [1, 2, 3]])
    # Ixx = integral(y^2 + z^2) about the mass centre.
    squared = diag.sum()/2-diag+v*center**2
    return np.r_[v, v*center, squared]


def trial(p, n):
    values, columns = json.loads(check_output([str(EXE), str(n), *map(str, p)]))
    return np.array(values), np.array(columns).T


def fit(target, start):
    p = np.array(start)
    history = []
    cache = {}

    def evaluate(q, n):
        key = (n, *q)
        if key not in cache:
            cache[key] = trial(q, n)
        return cache[key]

    for n, steps in [(32, 10), (128, 4), (256, 3), (512, 3)]:
        for _ in range(steps):
            values, jac = evaluate(p, n)
            r = (values-target)/SCALE
            step, _, rank, singular = np.linalg.lstsq(jac/SCALE[:, None], -r, rcond=None)
            assert rank == 5
            row = dict(p=p.tolist(), n=n, moments=values.tolist(), norm=float(np.linalg.norm(r)),
                       step=step.tolist(), singular=singular.tolist(), tries=[])
            history.append(row)
            if np.linalg.norm(step) < 1e-7:
                break
            for a in [1., .5, .25, .125, .0625]:
                q = p+a*step
                z, x, y, w, d = q
                if abs(z) >= 4 or min(x, y, w, d, 12-x-w, 10-y-d) < .25:
                    continue
                score = float(np.linalg.norm((evaluate(q, n)[0]-target)/SCALE))
                row["tries"].append([a, score])
                if score < row["norm"]:
                    p = q
                    break
            else:
                break
    return p, history


def main():
    results = []
    for truth in [[1.6, 2.65, 3.5, 6.1, 3.1], [-1.3, 4.15, 1.6, 3.1, 6.2]]:
        observed = measure(truth)
        for start in STARTS:
            p, hist = fit(observed, start)
            error = float(max(abs(p-truth)))
            independent = measure(p)
            print(truth, start, p, error, len(hist), flush=True)
            results.append(dict(truth=truth, target=observed.tolist(), start=start, recovered=p.tolist(),
                                fitted_occt=independent.tolist(), max_error=error, history=hist))
    (OUT/"roof_fit144.json").write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()

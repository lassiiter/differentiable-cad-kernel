"""Recover roof control heights from two OCCT measurements with a Rust pullback."""
from hashlib import sha256
import json
from pathlib import Path
import subprocess

import numpy as np

from patch_second import solid, OUT

EXE = Path("target/occt_inner/patch127.exe")
STARTS = [[1., 5.], [5., .5], [2., 2.]]


def reference(x):
    body = solid("dome", 0., lifts=x)
    assert body.isValid() and len(body.Solids()) == len(body.Shells()) == 1
    v = body.Volume()
    return np.array([v, v*(body.Center().y-5.)])


def withheld(x):
    body = solid("dome", 0., lifts=x)
    face, = [f for f in body.Faces() if f.geomType() == "BSPLINE"]
    return np.array([face.positionAt(u, v).z for u in [.2, .5, .8] for v in [.25, .5, .75]])


def trial(n, x):
    result = subprocess.check_output([EXE, str(n), *map(str, x)])
    return tuple(map(np.array, json.loads(result)))


def mesh(x, refine):
    coarse = trial(64, x)
    if not refine:
        return coarse
    fine = trial(128, x)
    high = tuple((4*f-c)/3 for c, f in zip(coarse, fine))
    if refine == 1:
        return high
    low = tuple((4*c-b)/3 for c, b in zip(coarse, trial(32, x)))
    return tuple((16*h-l)/15 for h, l in zip(high, low))


def fit(measurements, start, refine):
    x = np.array(start)
    y, jac = mesh(x, refine)
    # Each quantity depends linearly on the two heights for a graph with fixed xy.
    fit_x = x + np.linalg.solve(jac, measurements-y)
    pred, _ = mesh(fit_x, refine)
    assert max(abs(pred-measurements)) < 1e-7
    return dict(start=start, extrapolated=refine, initial=y, jacobian=jac,
                condition=np.linalg.cond(jac), solution=fit_x, fitted=pred,
                occt=reference(fit_x), holdout=withheld(fit_x))


def central(fn, x, h):
    return np.array([(fn(x+d)-fn(x-d))/(2*h) for d in h*np.eye(2)]).T


def check(x, refine):
    _, jac = mesh(x, refine)
    rows = []
    for h in [.01, .005]:
        fresh = central(lambda t: mesh(t, refine)[0], x, h)
        occ = central(reference, x, h)
        errors = [np.max(abs(jac-j)) for j in [fresh, occ]]
        assert errors[0] < 1e-6 and errors[1] < [.03, 2e-5, 1e-5][refine]
        rows.append(dict(step=h, within_1e_minus_5=bool(errors[1] < 1e-5), fresh=fresh, occt=occ, max_abs=errors))
    return dict(x=x, extrapolated=refine, jacobian=jac, probes=rows)


def run(truth):
    y = reference(truth)
    runs = [fit(y, start, refine) for start in STARTS for refine in range(3)]
    points = withheld(truth)
    for r in runs:
        r["error"] = max(abs(r["solution"]-truth))
        r["height_error"] = max(abs(r["holdout"]-points))
        assert r["error"] < (1e-5 if r["extrapolated"] else .01)
    print(truth, [max(r["error"] for r in runs if r["extrapolated"] == a) for a in range(3)])
    return dict(truth=truth, target=y, holdout=points, runs=runs)


if __name__ == "__main__":
    probes = [check(np.array(STARTS[0]), a) for a in range(3)]
    rows = [run(t) for t in [[3.2, 2.1], [.75, 4.3], [3.65, 3.65]]]
    report = dict(executable=sha256(EXE.read_bytes()).hexdigest(), checks=probes, rows=rows)
    OUT.with_name("patch_fit127.json").write_text(json.dumps(
        report, indent=2, default=lambda a:a.tolist(), allow_nan=False)+"\n", encoding="utf8")

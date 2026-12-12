"""Fit a round opening to independent OCCT moments, with no parameter priors."""
import json
import sys
from pathlib import Path
from subprocess import check_output

import cadquery as cq
import numpy as np
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps

from roof_fit import SCALE
from trim_roof import build
from rational_reference import OUT

EXE = Path("target/occt_inner/roof_fit162.exe")
STARTS = [[-.4, 5.2, 4.1, 2.7], [1.1, 7.3, 5.9, 1.4]]
LEVELS = [(32, 12), (128, 4), (256, 3)]


def measure(p):
    z, x, y, r = map(float, p)
    solid = build("whole", z).cut(cq.Solid.makeCylinder(r, 18, (x, y, -1)))
    assert solid.isValid() and len(solid.Solids()) == 1
    props = GProp_GProps()
    err = BRepGProp.VolumeProperties_s(solid.wrapped, props, 1.e-10)
    assert 0 <= err < 1.e-7
    v = props.Mass()
    d = np.array(props.CentreOfMass().Coord()) - [6., 5., 4.]
    inertia = props.MatrixOfInertia()
    diag = np.array([inertia.Value(i, i) for i in [1, 2, 3]])
    return np.r_[v, v*d, diag.sum()/2-diag+v*d*d] / SCALE


def trial(p, n):
    result = check_output([str(EXE), "bore", str(n), *map(str, p)], text=True)
    assert result.splitlines()[:-1] == ["faces=7"]
    values, jac = json.loads(result.splitlines()[-1])
    return np.array(values)/SCALE, np.array(jac).T/SCALE[:, None]


def central(f, p, h):
    return np.column_stack([(f(p+d)-f(p-d))/(2*h) for d in h*np.eye(4)])


def fit(target, start, occt, native=trial, levels=LEVELS):
    p = np.array(start)
    hist = []
    for n, steps in ([(0, 12)] if occt else levels):
        cache = {}
        def evaluate(q):
            if tuple(q) not in cache:
                cache[tuple(q)] = (measure(q), None) if occt else native(q, n)
            return cache[tuple(q)]

        for _ in range(steps):
            v, jac = evaluate(p)
            if occt:
                jac = central(measure, p, .001)
            residual = v-target
            direction, _, rank, singular = np.linalg.lstsq(jac, -residual, rcond=None)
            assert rank == 4
            row = dict(n=n, p=p.tolist(), norm=float(np.linalg.norm(residual)),
                       step=direction.tolist(), singular=singular.tolist(), tries=[])
            hist.append(row)
            if np.linalg.norm(direction) < 1e-7:
                break
            for a in [1., .5, .25, .125, .0625, .03125]:
                q = p+a*direction
                z, x, y, r = q
                if abs(z) >= 4 or r < .25 or min(x, y, 12-x, 10-y) < r+.05:
                    continue
                score = float(np.linalg.norm(evaluate(q)[0]-target))
                row["tries"].append([a, score])
                if score < row["norm"]:
                    p = q
                    break
            else:
                break
        hist[-1]["end"] = p.tolist()
    return p, hist


def run(noise):
    rng = np.random.default_rng(162)
    result = dict(scale=SCALE.tolist(), noise=noise, starts=STARTS, levels=LEVELS, fits=[])
    path = OUT/("bore_noise162.json" if noise else "bore_fit162.json")
    for truth in [[1.65, 3.6, 6.45, 1.85], [-1.2, 7.8, 3.6, 2.55]]:
        clean = measure(truth)
        target = clean+rng.normal(0, noise, len(clean))
        for start in STARTS:
            for occt in [False, True]:
                p, hist = fit(target, start, occt)
                independent = measure(p)
                error = float(max(abs(p-truth)))
                row = dict(occt=occt, start=start, truth=truth, clean=clean.tolist(),
                           target=target.tolist(), result=p.tolist(), measured=independent.tolist(),
                           max_error=error, history=hist)
                result["fits"].append(row)
                path.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
                print(truth, start, occt, p, error, len(hist), flush=True)


def gradients():
    data = []
    for p in map(np.array, STARTS):
        for h in [.0005, .00025]:
            ref = central(measure, p, h)
            for n in (32, 128):
                jac = trial(p, n)[1]
                fd = central(lambda q: trial(q, n)[0], p, h)
                row = dict(p=p.tolist(), h=h, n=n, occt=ref.tolist(), jac=jac.tolist(),
                           fresh=fd.tolist(), mesh_error=float(abs(fd-jac).max()),
                           occt_error=float(abs(ref-jac).max()))
                data.append(row)
                print(n, row["mesh_error"], row["occt_error"], flush=True)
    (OUT/"bore_jac162.json").write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    if sys.argv[1] == "grad":
        gradients()
    else:
        run(float(sys.argv[1]))

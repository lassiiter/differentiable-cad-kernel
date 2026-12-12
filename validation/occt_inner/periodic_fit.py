"""Fit an axis-aligned solid from OCCT mass observations only. Run from CAD root."""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path

import cadquery as cq
import numpy as np
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps

ROOT = Path("target/occt_inner")
EXE = ROOT / "periodic_fit150.exe"
OUT = Path("docs/results/occt_inner/fixtures")
STARTS = [[3.7, 4.4, 5.1, 1., -1., .5], [5.5, 2.6, 9.3, -2., 3., -2.]]
# Fixed units for volume, centroid and diagonal covariance.
UNITS = np.array([200., 4., 4., 4., 5., 5., 5.])


def observe(p, method="adaptive"):
    a, b, h, x, y, z = map(float, p)
    body = cq.Workplane("XY").ellipse(a, b).extrude(h).val().translate((x, y, z))
    assert body.isValid() and len(body.Solids()) == 1
    props = GProp_GProps()
    if method == "adaptive":
        BRepGProp.VolumeProperties_s(body.wrapped, props, 1.e-10)
    elif method == "gk":
        err = BRepGProp.VolumePropertiesGK_s(body.wrapped, props, 1.e-10, True, True, True, True)
        assert err >= 0
    else:
        assert method == "standard"
        BRepGProp.VolumeProperties_s(body.wrapped, props)
    mass = props.Mass()
    inertia = props.MatrixOfInertia()
    diagonal = np.array([inertia.Value(i, i) for i in (1, 2, 3)])
    return np.r_[mass, props.CentreOfMass().Coord(), (diagonal.sum()/2-diagonal)/mass]


def trial(p, n):
    raw = np.array(json.loads(subprocess.check_output([str(EXE), str(n), *map(str, p)])))
    assert raw.shape == (7, 7) and np.isfinite(raw).all()
    base, jac = raw[0], raw[1:].T
    v = base[0]
    normalized = base[1:]/v
    gradient = (jac[1:]-normalized[:, None]*jac[0])/v
    center = normalized[:3]
    values = np.r_[v, center, normalized[3:]-center**2]
    columns = np.vstack([jac[0], gradient[:3], gradient[3:]-2*center[:, None]*gradient[:3]])
    return values, columns


def fit(target, start):
    p = np.array(start)
    stages = []
    for n in (32, 128, 512):
        history = []
        values, jac = trial(p, n)
        for _ in range(14):
            r = (values-target)/UNITS
            delta, _, rank, s = np.linalg.lstsq(jac/UNITS[:, None], -r, rcond=None)
            assert rank == 6
            row = dict(q=p.tolist(), score=float(np.linalg.norm(r)), change=delta.tolist(),
                       singular=s.tolist(), tries=[])
            history.append(row)
            if np.linalg.norm(delta) < 1e-9:
                break
            for t in [1., .5, .25, .125, .0625, .03125]:
                q = p+t*delta
                if min(q[:3]) <= 0:
                    continue
                candidate, columns = trial(q, n)
                score = float(np.linalg.norm((candidate-target)/UNITS))
                row["tries"].append([t, score])
                if score < row["score"]:
                    p, values, jac = q, candidate, columns
                    break
            else:
                break
        stages.append(dict(n=n, fitted=p.tolist(), observations=values.tolist(), history=history))
    return stages


def derivatives(p, n, method):
    values, jac = trial(p, n)
    result = dict(p=p, n=n, mesh=values.tolist(), jac=jac.tolist(), pairs=[])
    for h in (1e-3, 5e-4):
        for i, d in enumerate(h*np.eye(6)):
            fresh = (trial(p+d, n)[0]-trial(p-d, n)[0])/(2*h)
            occt = (observe(p+d, method)-observe(p-d, method))/(2*h)
            result["pairs"].append(dict(h=h, col=i, fresh=fresh.tolist(), occt=occt.tolist(),
                fresh_error=float(max(abs(fresh-jac[:, i]))), occt_error=float(max(abs(occt-jac[:, i])))))
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--standard", action="store_true", help="Use non-adaptive integration on native ellipses")
    parser.add_argument("--round", type=int, help="Use a separate numbered executable and output")
    args = parser.parse_args()
    method = "standard" if args.standard else "adaptive"
    global EXE
    if args.round is not None:
        EXE = ROOT / f"periodic_fit{args.round}.exe"
    template = ROOT/"trim/nurbcyl.step"
    result = dict(template=hashlib.sha256(template.read_bytes()).hexdigest(), units=UNITS.tolist(),
                  solver=hashlib.sha256(EXE.read_bytes()).hexdigest(), fits=[], checks=[])
    for truth in [[5.8, 1.9, 8.1, -3.2, .3, 1.8], [2.1, 4.9, 3.4, 1.7, -2.9, -4.1],
                  [3.3, 3.27, 11.2, 4.1, 1.2, -1.3]]:
        observed = observe(truth, method)
        for start in STARTS:
            stages = fit(observed, start)
            for row in stages:
                row["max_error"] = float(max(abs(np.array(row["fitted"])-truth)))
                row["recheck"] = observe(row["fitted"], method).tolist()
            result["fits"].append(dict(truth=truth, target=observed.tolist(), start=start, stages=stages))
            print(truth, start, [s["max_error"] for s in stages], flush=True)
    for p in STARTS:
        for n in [32, 128, 512]:
            row = derivatives(p, n, method)
            result["checks"].append(row)
            print(p, n, [max(r[k] for r in row["pairs"]) for k in ("fresh_error", "occt_error")], flush=True)
    name = "periodic_fit151.json" if method == "standard" else "periodic_fit150.json"
    if args.round is not None:
        name = f"periodic_fit{args.round}.json"
    (OUT/name).write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()

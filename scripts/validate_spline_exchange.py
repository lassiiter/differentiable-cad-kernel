"""Check exported bicubic graphs and dcad reimports against independent integrals."""

import argparse
import importlib.metadata
import json
from pathlib import Path
import random
import subprocess
import tempfile

import cadquery as cq
import numpy as np


def cases(reserved):
    if not reserved:
        for a, b in [(1., 1.), (1e9, 1e9), (1e-40, 1e-40), (1e-40, 1e40)]:
            for w in [1., 1.3]:
                yield (12., 10., 8., 2., w, a, b)
        return
    rng = random.Random(293761)
    for _ in range(16):
        x, y, z = (rng.uniform(2., 30.) for _ in range(3))
        lift = z*rng.uniform(.1, .7)
        a, b = (10**rng.uniform(-40., 40.) for _ in range(2))
        for w in [1., rng.uniform(.7, 1.4)]:
            yield x, y, z, lift, w, a, b


def moments(case, order):
    # A single off-plane pole at Bernstein index (1,1). The remaining poles
    # form an affine graph. Apply the rational correction to that graph.
    x, y, z, lift, w, _, _ = case
    roots, weights = np.polynomial.legendre.leggauss(order)
    u, v = np.meshgrid((roots+1)/2, (roots+1)/2)

    def basis(t):
        return 3*t*(1-t)**2

    def deriv(t):
        return 3*(1-t)*(1-3*t)

    b = basis(u)*basis(v)
    d = 1+(w-1)*b
    f, g = 1/3-u, 1/3-v
    px = x*(1/3-f/d)
    py = y*(1/3-g/d)
    pz = z+lift*w*b/d
    jac = x*y*(1+(w-1)*(f*deriv(u)*basis(v)+g*basis(u)*deriv(v))/d)/d**2
    assert np.min(jac) > 0
    cells = np.outer(weights, weights)*jac*pz/4
    vol = cells.sum()
    if w == 1.:
        assert abs(vol/(x*y*(z+lift/16))-1) < 1e-12
    center = (cells*np.array([px, py, pz/2])).sum(axis=(1, 2))/vol
    return vol, center


def compare(path, volume, center):
    if not path.exists():
        return dict(ok=False, error="Missing STEP file")
    try:
        s = cq.importers.importStep(str(path)).val()
        delta = float(abs(s.Volume(1e-9)/volume-1))
        err = float(np.linalg.norm(np.array(s.Center().toTuple())-center))
        valid = s.isValid() and len(s.Solids()) == 1
        return dict(ok=valid and delta < 1e-6 and err < 1e-5, valid=valid,
                    volume_rel=delta, center_mm=err)
    except Exception as exc:
        return dict(ok=False, error=repr(exc))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--reserved", action="store_true")
    args = parser.parse_args()
    inputs = list(cases(args.reserved))
    rows = []
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  occt=importlib.metadata.version("cadquery-ocp"), reserved=args.reserved, rows=rows)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        command = ["cargo", "run", "--quiet", "--locked", "--release", "-p",
                   "vcad-kernel-step", "--example", "spline_exchange", "--", tmp]
        batch = "".join(" ".join(map(str, case))+"\n" for case in inputs)
        run = subprocess.run(command, input=batch, text=True, check=True, stderr=subprocess.PIPE)
        report["diagnostics"] = run.stderr.splitlines()
        for i, x in enumerate(inputs):
            volume, center = moments(x, 48)
            coarse, ctr = moments(x, 24)
            assert abs(coarse/volume-1) < 1e-12 and np.linalg.norm(ctr-center) < 1e-10
            rows.append(dict(x=x, expected_mm3=volume, expected_center=center.tolist(),
                             direct=compare(Path(tmp)/f"{i}.step", volume, center),
                             reexport=compare(Path(tmp)/f"{i}-read.step", volume, center)))
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    for key in ("direct", "reexport"):
        print(key, sum(row[key]["ok"] for row in rows), "/", len(rows))
    return all(row[k]["ok"] for row in rows for k in ("direct", "reexport"))


if __name__ == "__main__":
    raise SystemExit(int(not main()))

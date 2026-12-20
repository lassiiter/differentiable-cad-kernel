"""Run the joined study on the exact handles used by the optimizer."""

import argparse
from hashlib import sha256
import json
from math import cos, radians, sin
from pathlib import Path
import random
import resource
import subprocess
import tempfile
from time import perf_counter

import cadquery as cq
import numpy as np
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
import torch

from solidgrad import _solidgrad
from check_bore_study import require
from joined_fields import mesh, motion
from validate_bore_web import SCOPES
from validate_drilled_rounds import occt
from validate_joined_bores import geometry
from validate_joined_solver import solve
from validate_joined_stock import cohort, reference, RES
from validate_joined_torch import capture, part, theta


def reserved():
    seed = 364877
    draw = random.Random(seed).uniform
    for i in range(32):
        a, b = draw(.7, 1.1), draw(.7, 1.1)
        gap = -10**draw(-5., -.5)
        angle = radians(draw(0., 360.))
        d = (a+b+gap)/2
        u, v = d*cos(angle), d*sin(angle)
        x = [12., 10., 8., 1.25, a, 6.-u, 5.-v, draw(-45., 45.), draw(-45., 45.), b, 6.+u, 5.+v]
        shift = [draw(-5., 5.) for _ in range(3)]
        for reverse in (False, True):
            y = x.copy()
            if reverse:
                y[4:7], y[9:12] = x[9:12], x[4:7]
            yield dict(seed=seed, id=i, reverse=reverse, scope=SCOPES[i % 4], x=y, shift=shift, gap=gap)


def cases(held):
    for i, row in enumerate(reserved() if held else cohort()):
        for n in RES:
            yield dict(index=i, row=row, segments=n)


def measure(shape, row):
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape.wrapped, props, 1e-9)
    inertia = props.MatrixOfInertia()
    return dict(**geometry(shape, row), mass=props.Mass(), center=props.CentreOfMass().Coord(),
                inertia=[[inertia.Value(i, j) for j in range(1, 4)] for i in range(1, 4)])


def stage(out, key, fn):
    t = perf_counter()
    record = out[key] = {}
    try:
        result = fn(record)
        json.dumps(record, allow_nan=False)
        return result
    except Exception as exc:
        record.clear()
        record.update(failure=repr(exc))
    finally:
        record["elapsed"] = perf_counter()-t


def state(row, x, program, q, n, path):
    args = row["scope"], x, row["shift"]
    ref = reference(*args)
    out = dict(x=x, ref=ref)
    model = dict(row, x=x, expected=ref["mm3"])

    def export(record):
        data = q.export_step_bytes()
        path.write_bytes(data)
        shape = cq.importers.importStep(str(path)).val()
        record.update(size=len(data), **measure(shape, model))

    stage(out, "occt", lambda r: r.update(measure(occt(*args), model)))
    if q is None:
        out["missing"] = "no accepted handle, see capture"
        return out
    stage(out, "boundary", lambda r: r.update(signature=q.signature.as_tuple(), **q.boundary_report()))
    stage(out, "mesh", lambda r: r.update(mesh(q)))
    stage(out, "step", export)
    stage(out, "motion", lambda r: motion(row, x, program, q, n, r))
    return out


def evaluate(case, path):
    row, n = case["row"], case["segments"]
    x, shift = row["x"], row["shift"]
    out = {}

    def build(record):
        p = part(row["scope"], x, shift, variable_shift=True)
        record["graph"] = sha256(p.spec_json.encode()).hexdigest()
        return p, capture(p, theta(row, x+shift), n)

    def optimize(record):
        result, stats = solve(row, "height", n, p, q, variable_shift=True)
        record.update(stats)
        return result.best_capture

    t = perf_counter()
    p, q = stage(out, "capture", build) or (None, None)
    out["base"] = state(row, x, p, q, n, path)
    if q is not None:
        best = stage(out, "fit", optimize)
        if best is not None:
            out["best"] = state(row, out["fit"]["best"]["x"], p, best, n, path)
        else:
            out["missing"] = "best state unavailable, see fit"
    else:
        out["missing"] = "fit and best state unavailable, see capture"
    out.update(seconds=perf_counter()-t, peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    return out


def header(held):
    require(hasattr(_solidgrad, "capture_joined"), "requires joined-bore-study")
    subprocess.run(["git", "diff", "--quiet", "HEAD", "--", "scripts", "crates", "python"], check=True)
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    scripts = Path(__file__).parent
    files = ("validate_joined_integrated.py", "joined_fields.py", "validate_joined_solver.py")
    return dict(revision=revision, reserved=held, torch=torch.__version__, cadquery=cq.__version__,
                numpy=np.__version__, extension=sha256(Path(_solidgrad.__file__).read_bytes()).hexdigest(),
                sources={f: sha256((scripts/f).read_bytes()).hexdigest() for f in files})


def run(root, held, shard, parts):
    require(0 <= shard < parts, "shard")
    root.mkdir(exist_ok=True, parents=True)
    meta = header(held)
    with tempfile.TemporaryDirectory() as tmp:
        for k, case in enumerate(cases(held)):
            if k % parts != shard:
                continue
            dest = root/f"{k:04}.json"
            key = dict(header=meta, case=case)
            if dest.exists():
                prev = json.loads(dest.read_bytes())
                require(all(prev[f] == v for f, v in key.items()) and "result" in prev, dest)
                continue
            result = evaluate(case, Path(tmp)/"joined.step")
            temp = dest.with_suffix(".tmp")
            temp.write_text(json.dumps(dict(**key, result=result), allow_nan=False, separators=(",", ":")))
            temp.replace(dest)
            print(k, round(result["seconds"], 3), result.get("missing", ""), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("root", type=Path)
    ap.add_argument("--reserved", action="store_true")
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--parts", type=int, default=1)
    args = ap.parse_args()
    run(args.root, args.reserved, args.shard, args.parts)

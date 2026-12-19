"""Re-evaluate archived joined-bore states and differentiate physical volume."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import resource
import tempfile
from time import perf_counter

import cadquery as cq
import numpy as np
import torch

from check_bore_study import require
from joined_fields import backward
from probe_joined_solver import header
from probe_joined_volume import datasets
from validate_bore_web import steps
from validate_joined_bores import geometry
from validate_joined_motion import PARAMS
from validate_joined_torch import part, theta


def signed(q, params, direction, h):
    record = dict(h=h, values=[])
    for sign in (1, -1):
        try:
            trial = q.trial((params+sign*h*direction).tolist(), retain_for_grad=False)
            require(q.same_mesh_layout(trial), "changed incidence")
            record["values"].append(trial.solid_volume)
        except Exception as exc:
            record["values"].append(dict(error=repr(exc)))
    return record


def state(p, q, row, n, x, expected, path):
    values = theta(row, x+row["shift"])
    y = torch.tensor(values, dtype=torch.float64, requires_grad=True)
    value = p.joined_volume(y, circle_segments=int(n), pre_captured=q)
    gradient, = torch.autograd.grad(value, y)
    _, mesh_slope, _, _ = backward(p, q, values, n)
    result = dict(volume=q.solid_volume, torch_volume=value.item(),
                  gradient=q.solid_volume_pullback(1.), torch_gradient=gradient.tolist(),
                  mesh=q.volume, mesh_slope=mesh_slope, boundary=q.boundary_report(),
                  signature=q.signature.as_tuple(), directions=[])
    try:
        path.write_bytes(q.export_step_bytes())
        shape = cq.importers.importStep(str(path)).val()
        result["step"] = geometry(shape, dict(row, x=x, expected=expected))
    except Exception as exc:
        result["step"] = dict(error=repr(exc))
    t = perf_counter()
    for i, e in zip(theta(row, list(range(15))), np.eye(len(values)), strict=True):
        hs = steps(abs(row["gap"])) if i in PARAMS else (1e-4, 1e-5)
        result["directions"].append(dict(i=i, rate=q.solid_volume_rate(e.tolist()),
                                         probes=[signed(q, values, e, h) for h in hs]))
    result["probes_s"] = perf_counter()-t
    return result


def evaluate(item, path):
    case = item["case"]
    row, n = case["row"], case["segments"]
    p = part(row["scope"], row["x"], row["shift"], variable_shift=True)
    require(sha256(p.spec_json.encode()).hexdigest() == item["result"]["capture"]["graph"], "graph")
    result = {}
    start = perf_counter()
    base = p.capture_joined(p.initial_theta(), circle_segments=int(n))
    for name in ("base", "best"):
        prior = item["result"][name]
        x = prior["x"]
        try:
            q = base if name == "base" else base.trial(theta(row, x+row["shift"]))
            result[name] = state(p, q, row, n, x, prior["ref"]["mm3"], path)
        except Exception as exc:
            result[name] = dict(failure=repr(exc))
    return dict(**result, elapsed=perf_counter()-start, peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def run(root, shard, parts):
    root.mkdir(exist_ok=True, parents=True)
    meta = dict(**header(), driver=sha256(Path(__file__).read_bytes()).hexdigest(),
                cadquery=cq.__version__, numpy=np.__version__)
    with tempfile.TemporaryDirectory() as tmp:
        for name, digest, rows in datasets():
            for k, item in enumerate(rows):
                if k % parts != shard:
                    continue
                dest = root/f"{name}-{k:04}.json"
                key = dict(header=meta, archive=digest, case=item["case"])
                if dest.exists():
                    saved = json.loads(dest.read_bytes())
                    require(all(saved[f] == v for f, v in key.items()) and "result" in saved, dest)
                    continue
                try:
                    result = evaluate(item, Path(tmp)/"volume.step")
                except Exception as exc:
                    result = dict(failure=repr(exc))
                temp = dest.with_suffix(".tmp")
                temp.write_text(json.dumps(dict(**key, result=result), separators=(",", ":"), allow_nan=False))
                temp.replace(dest)
                print(name, k, result.get("elapsed", result.get("failure")), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("root", type=Path)
    ap.add_argument("--parts", type=int, default=1)
    ap.add_argument("--shard", type=int, default=0)
    args = ap.parse_args()
    require(0 <= args.shard < args.parts, "shard")
    run(args.root, args.shard, args.parts)

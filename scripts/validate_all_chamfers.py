"""Static and signed motion checks for the two whole-box bevel entry points."""

import argparse
import hashlib
import json
from pathlib import Path
import random
import subprocess
import tempfile
from time import perf_counter_ns

import cadquery as cq
import numpy as np

import solidgrad._solidgrad
from probe_all_chamfers import cases, evaluate, model, RESOLUTIONS
from validate_bore_arrays import motion

SEED = 429743
METHODS = ("chamfer", "chamfer_edges")


def fixtures(reserved):
    if not reserved:
        yield from cases()
        return
    rng = random.Random(SEED)
    for _ in range(32):
        size = [rng.uniform(6., 20.) for _ in range(3)]
        d = min(size)*rng.uniform(.04, .495)
        pose = [rng.uniform(-55., 55.) for _ in range(2)] + [rng.uniform(-10., 10.) for _ in range(3)]
        yield [*size, d, *pose], False
        for extra in (0., .001):
            yield [*size, min(size)/2+extra, *pose], True


def inputs(mode, reserved):
    for j, (x, refuse) in enumerate(fixtures(reserved)):
        if mode != "static" and refuse:
            continue
        for method in METHODS:
            for n in (RESOLUTIONS if mode == "motion" else (None,)):
                yield dict(id=j, x=x, refuse=refuse, method=method, segments=n)


def cost(r, p, *, details=False):
    x = r["x"]
    y = x.copy()
    y[3] -= 1e-6
    r["trials"] = []
    for _ in range(6):
        q = {}
        r["trials"].append(q)
        try:
            start = perf_counter_ns()
            h = p.capture(x, circle_segments=48)
            q["capture_ms"] = (perf_counter_ns()-start)/1e6
            if details:
                q.update(build_ms=h.build_ms, plan_ms=h.capture_ms, vertices=h.num_vertices, triangles=h.num_triangles)
            rng = np.random.default_rng(473)
            w, z = [rng.standard_normal(len(b)//8).tobytes() for b in
                    (h.vertices_f64_bytes(), h.corner_normals_f64_bytes())]
            start = perf_counter_ns()
            h.evaluate_frozen_f64_bytes(y)
            h.evaluate_frozen_normals_f64_bytes(y)
            q["replay_ms"] = (perf_counter_ns()-start)/1e6
            start = perf_counter_ns()
            h.backward_with_normals_bytes(w, z)
            q["reverse_ms"] = (perf_counter_ns()-start)/1e6
        except Exception as exc:
            q["error"] = repr(exc)[:420]
    return all("error" not in q for q in r["trials"])


def run(args):
    data = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                cadquery=cq.__version__, seed=SEED if args.reserved else None, mode=args.mode)
    rows = []
    if args.output.exists():
        previous = json.loads(args.output.read_bytes())
        rows = previous.pop("rows")
        if previous != data:
            raise ValueError("different run")
    with tempfile.TemporaryDirectory() as folder:
        for i, r in enumerate(inputs(args.mode, args.reserved)):
            if i < len(rows):
                if not all(rows[i][k] == v for k, v in r.items()):
                    raise ValueError("different inputs")
                continue
            try:
                if args.mode == "static":
                    r["ok"] = evaluate(r, Path(folder)/f"{i}.step")
                else:
                    p = model(r["x"], r["method"])
                    if args.mode == "cost":
                        r["ok"] = cost(r, p)
                    else:
                        r["ok"] = motion(r, p, r["segments"], indices=range(9), check_rounding=True)
            except Exception as exc:
                r.update(ok=False, error=repr(exc)[:420])
            rows.append(r)
            tmp = args.output.with_suffix(".tmp")
            tmp.write_text(json.dumps(dict(**data, rows=rows), allow_nan=False, separators=(",", ":"))+"\n")
            tmp.replace(args.output)
            print(r["id"], r["method"], r["segments"], r["ok"], r.get("error", ""), flush=True)
    return all(r["ok"] for r in rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--mode", choices=("static", "motion", "cost"), default="static")
    parser.add_argument("--reserved", action="store_true")
    raise SystemExit(int(not run(parser.parse_args())))

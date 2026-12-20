"""Test oblique trial rejection and profile the Python interface on one CPU."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
from time import perf_counter_ns

from solidgrad import _solidgrad
import torch

from check_bore_study import require
from probe_joined_guard_pose import ANGLES, cases, parameters
from time_joined_replay import inputs
from validate_joined_program import request
from validate_joined_torch import capture, forward, load, mixed, part, RES, terms, theta


def timed(fn, *args):
    start = perf_counter_ns()
    out = fn(*args)
    return out, (perf_counter_ns()-start)/1000


def inspect(p, x, q, n):
    y = torch.tensor(x, dtype=torch.float64, requires_grad=True)
    outputs, forward_us = timed(forward, p, y, q, n)
    v, _, normal, _, _, meta = outputs
    lp, ln = terms(v, normal)
    (gradient,), backward = timed(torch.autograd.grad, lp+ln, y)
    # Include materialization of the five independent Python bytes objects.
    _, copies = timed(lambda: (q.vertices_f64_bytes(), q.triangles_u32_bytes(), q.corner_normals_f64_bytes(),
                               q.attr_triangles_u32_bytes(), q.triangle_faces_u32_bytes()))
    return dict(forward=forward_us, backward=backward, copies=copies,
                native=meta.backward_timing_ms["total_ms"]*1000, gradient=gradient.tolist())


def graph(row, p):
    out = {}
    base, edit = theta(row, row["x"]), theta(row, mixed(row))
    for n in RES:
        q, build = timed(capture, p, base, n)
        a = inspect(p, base, q, n)
        child, trial = timed(q.trial, edit)
        require(q.same_mesh_layout(child), "lost edit")
        start = perf_counter_ns()
        try:
            child.trial([1.]+edit[1:])
        except _solidgrad.CadBuildError:
            reject = (perf_counter_ns()-start)/1000
        else:
            raise ValueError("unsafe trial")
        b = inspect(p, edit, child, n)
        out[n] = dict(build=build, trial=trial, reject=reject, states=[a, b])
    return out


def measure(row, worker):
    p = part(row["scope"], row["x"], row["shift"])
    blocks = []
    for i in range(8):
        block = {}
        for kind in ("native", "torch")[::(-1 if i % 2 else 1)]:
            block[kind] = request(row, worker, timing=True) if kind == "native" else graph(row, p)
        blocks.append(block)
    return dict(**row, blocks=blocks)


def pose():
    controls = load(Path("docs/results/joined-capture"), "pose")["rows"]
    for row, prior in zip(cases(), controls, strict=True):
        require(all(prior[k] == v for k, v in row.items()), row)
        p = part(row["scope"], row["x"], row["shift"])
        results = {}
        for n in RES:
            q = capture(p, theta(row, row["x"]), n)
            outcomes = []
            before = q.vertices_f64_bytes(), q.corner_normals_f64_bytes()
            for a, ref in zip(ANGLES+[0], prior["result"][n]["edits"], strict=True):
                x = theta(row, parameters(a, row["reverse"]))
                start = perf_counter_ns()
                try:
                    child = q.trial(x)
                except _solidgrad.TopologyChangedError as e:
                    require(ref["min_mm2"] < 0 and ref["error"] in str(e), str(e))
                    outcome = ref["error"]
                else:
                    require(ref["min_mm2"] > 0 and q.same_mesh_layout(child), a)
                    child.validate_reuse(p.rust_program, x, int(n), 1, True, q.signature)
                    outcome = "accepted"
                outcomes.append([a, outcome, (perf_counter_ns()-start)/1000])
                require(before == (q.vertices_f64_bytes(), q.corner_normals_f64_bytes()), a)
            results[n] = outcomes
        yield dict(**row, result=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--pose", action="store_true")
    args = parser.parse_args()
    cpu = min(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {cpu})
    info = dict(cpu=cpu, revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                extension=hashlib.sha256(Path(_solidgrad.__file__).read_bytes()).hexdigest(), torch=torch.__version__)
    if args.pose:
        info["rows"] = list(pose())
    else:
        info["sha256"] = hashlib.sha256(args.binary.read_bytes()).hexdigest()
        with subprocess.Popen([args.binary.resolve()], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True) as worker:
            info["rows"] = [measure(r, worker) for r in inputs()]
            worker.stdin.close()
            require(worker.wait() == 0, "native worker")
        info["peak_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    args.output.write_text(json.dumps(info, allow_nan=False, separators=(",", ":"))+"\n")

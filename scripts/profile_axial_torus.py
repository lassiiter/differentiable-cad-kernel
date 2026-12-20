"""Measure CPU costs on the fixed development cut, with all samples in milliseconds."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import resource
import subprocess
import time

import numpy as np

import solidgrad._solidgrad
from validate_axial_torus import model


def measure(fn):
    times = []
    for _ in range(6):
        start = time.perf_counter_ns()
        fn()
        times.append((time.perf_counter_ns()-start)/1e6)
    return dict(first=times[0], warm=times[1:])


def profile(x, n, build=model):
    p = build(x, False)
    program = p._rust

    def capture():
        return p.capture(x, circle_segments=n)

    timings = dict(build_and_step=measure(lambda: program.export_step_bytes(x)),
                   build_and_capture=measure(capture))
    handle = capture()
    rng = np.random.default_rng(93)
    w, k = [rng.standard_normal(len(data)//8).tobytes() for data in
            (handle.vertices_f64_bytes(), handle.corner_normals_f64_bytes())]
    moved = list(x)
    moved[2] += 1e-5
    timings.update(position_replay=measure(lambda: handle.evaluate_frozen_f64_bytes(moved)),
                   normal_replay=measure(lambda: handle.evaluate_frozen_normals_f64_bytes(moved)),
                   forward_offset=measure(lambda: handle.forward_velocities_bytes(2)),
                   backward=measure(lambda: handle.backward_with_normals_bytes(w, k)))
    return dict(segments=n, vertices=len(w)//24, corners=len(k)//24, ms=timings)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--near-contact", action="store_true")
    group.add_argument("--coaxial", action="store_true")
    group.add_argument("--coaxial-subtract", action="store_true")
    args = parser.parse_args()
    x = [5., 2., .4, 35., -25.]
    if args.coaxial or args.coaxial_subtract:
        from functools import partial
        from validate_coaxial_torus import program
        x = [5., 2., 4.6, 33., -24., .5, 17.]
        rows = [dict(x=x, **profile(x, n, partial(program, subtract=args.coaxial_subtract))) for n in (16, 32, 64, 128)]
        for row in rows:
            row["ms"]["forward_radius"] = row["ms"].pop("forward_offset")
    elif args.near_contact:
        rows = []
        for gap in (1., .1, .01, .001):
            point = [5., 2., 2.-gap, 35., -25.]
            rows.append(dict(x=point, **profile(point, 64)))
    else:
        rows = [dict(x=x, **profile(x, n)) for n in (16, 32, 64, 128)]
    data = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                python=platform.python_version(), system=platform.platform(),
                threads={k: os.environ.get(k) for k in
                         ("RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS")},
                rows=rows,
                peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    if args.coaxial_subtract:
        data["operation"] = "difference"
    args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")

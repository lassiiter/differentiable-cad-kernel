"""Measure CPU costs on the fixed development cut, with all samples in milliseconds."""

import hashlib
import json
import os
from pathlib import Path
import platform
import resource
import subprocess
import sys
import time

import numpy as np

import dcad._dcad
from validate_axial_torus import model


def measure(fn):
    times = []
    for _ in range(6):
        start = time.perf_counter_ns()
        fn()
        times.append((time.perf_counter_ns()-start)/1e6)
    return dict(first=times[0], warm=times[1:])


def profile(x, n):
    p = model(x, False)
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
    x = [5., 2., .4, 35., -25.]
    data = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                sha256=hashlib.sha256(Path(dcad._dcad.__file__).read_bytes()).hexdigest(),
                python=platform.python_version(), system=platform.platform(), x=x,
                threads={k: os.environ.get(k) for k in
                         ("RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS")},
                rows=[profile(x, n) for n in (16, 32, 64, 128)],
                peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    Path(sys.argv[1]).write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")

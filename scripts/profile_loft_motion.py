"""Measure fresh-capture loft costs with multiple active twist coefficients."""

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

import solidgrad as dc
import solidgrad._solidgrad


def measure(prepare, call):
    samples = []
    for _ in range(6):
        handle = prepare()
        start = time.perf_counter_ns()
        call(handle)
        samples.append((time.perf_counter_ns()-start)/1e6)
    return dict(first=samples[0], warm=samples[1:])


def profile(count):
    m = dc.Model()
    theta = [.5/count]*count
    # A left-associated sum of 128 terms exceeds the JSON recursion limit.
    terms = [m.param(f"k{i}", v) for i, v in enumerate(theta)]
    while len(terms) > 1:
        terms = [a+b for a, b in zip(terms[::2], terms[1::2], strict=True)]
    k = terms[0]
    base = [(-3., -2.), (3., -2.), (3., 2.), (-3., 2.)]
    upper = [(2*x-k*y, 2*y+k*x) for x, y in base]
    p = m.compile(m.loft([dict(points=base), dict(points=upper, origin=(0., 0., 10.))]))

    def capture():
        return p.capture(theta, circle_segments=32)

    timings = dict(capture=measure(lambda: None, lambda _: capture()))
    handle = capture()
    rng = np.random.default_rng(93)
    w, z = [rng.standard_normal(len(data)//8).tobytes() for data in
            (handle.vertices_f64_bytes(), handle.corner_normals_f64_bytes())]
    timings["velocity"] = measure(capture, lambda h: h.forward_velocities_bytes(0))
    timings["reverse"] = measure(capture, lambda h: h.backward_with_normals_bytes(w, z))
    return dict(params=count, vertices=len(w)//24, corners=len(z)//24, ms=timings)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  system=platform.platform(), python=platform.python_version(),
                  threads={k: os.environ.get(k) for k in
                           ("RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS")},
                  rows=[profile(count) for count in (1, 8, 32, 128)],
                  peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")

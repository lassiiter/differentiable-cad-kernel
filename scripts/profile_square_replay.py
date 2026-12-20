"""Repeat the two flagged square position timings and verify identical geometry."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

import solidgrad._solidgrad
from validate_roof_cuts import cases, model


def profile(n):
    x = list(cases(False))[1]
    p = model(x, False)
    base = p.capture(x, circle_segments=n)
    y = x.copy()
    y[3] += 1e-5
    times = []
    reference = None
    for _ in range(101):
        start = time.perf_counter_ns()
        positions = base.evaluate_frozen_f64_bytes(y)
        times.append((time.perf_counter_ns()-start)/1e6)
        if reference is None:
            reference = positions
        if reference != positions:
            raise ValueError("positions changed on repeated replay")
    return dict(x=x, edit=y, segments=n, first_ms=times[0], warm_ms=times[1:],
                samples=len(reference)//24, position_sha256=hashlib.sha256(reference).hexdigest(),
                index_sha256=hashlib.sha256(base.triangles_u32_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  threads={k: os.environ.get(k) for k in
                           ("RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS")},
                  rows=[profile(n) for n in (24, 48)])
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")

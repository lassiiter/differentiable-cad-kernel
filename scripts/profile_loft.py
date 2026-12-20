"""Measure loft construction and capture on regular, matched inputs."""

import hashlib
import json
from pathlib import Path
import resource
import subprocess
import sys
import time

import solidgrad._solidgrad
from validate_loft_intervals import model


def times(call):
    samples = []
    for _ in range(8):
        start = time.perf_counter_ns()
        call()
        samples.append((time.perf_counter_ns()-start)/1e6)
    return samples


def main(path):
    rows = []
    for n in (4, 16, 64):
        for angle in (0., 75.):
            x = (n, 1., 1.3, angle, 0., 0., 0., 0.)
            p = model(x)
            theta = [10.]
            step = times(lambda: p._rust.export_step_bytes(theta))
            capture = times(lambda: p.capture(theta, circle_segments=32))
            handle = p.capture(theta, circle_segments=32)
            rows.append(dict(x=x, step_ms=step, capture_ms=capture,
                             vertices=len(handle.vertices_f64_bytes())//24))
    data = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, rows=rows)
    path.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))

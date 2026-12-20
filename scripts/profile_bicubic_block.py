"""Measure a fixed eight-parameter bicubic block at two capture resolutions."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import resource
import subprocess

import numpy as np

import solidgrad._solidgrad
from profile_loft_motion import measure
from validate_bicubic_block import model


def profile(x, segments, build=model, *, height_segments=2):
    p = build(x)

    def capture():
        return p.capture(x, circle_segments=segments, height_segments=height_segments)

    ms = dict(build_step=measure(lambda: None, lambda _: p._rust.export_step_bytes(x)),
              capture=measure(lambda: None, lambda _: capture()))
    base = capture()
    rng = np.random.default_rng(237)
    w, z = [rng.standard_normal(len(data)//8).tobytes() for data in
            (base.vertices_f64_bytes(), base.corner_normals_f64_bytes())]
    edited = x.copy()
    edited[3] += 1e-5  # Local replay checks a 1e-3 mm correspondence radius.
    ms.update(replay=measure(lambda: base, lambda h: h.evaluate_frozen_f64_bytes(edited)),
              normals=measure(lambda: base, lambda h: h.evaluate_frozen_normals_f64_bytes(edited)),
              velocity=measure(capture, lambda h: h.forward_velocities_bytes(3)),
              reverse=measure(capture, lambda h: h.backward_with_normals_bytes(w, z)))
    return dict(x=x, segments=segments, vertices=len(w)//24, split_normals=len(z)//24, ms=ms)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    choice = parser.add_mutually_exclusive_group()
    choice.add_argument("--cuts", action="store_true")
    choice.add_argument("--narrow", action="store_true")
    args = parser.parse_args()
    if args.cuts or args.narrow:
        from functools import partial
        from validate_roof_cuts import cases, model as cut_model
        x = list(cases(False))[1]
        if args.narrow:
            x[5] = 12. - x[7] - 3e-5
        rows = [dict(circle=c, **profile(x, n, partial(cut_model, circle=c)))
                for c in (False, True) for n in (24, 48)]
    else:
        rows = [profile([12., 10., 8., 2., -1., 4., -3., 32.], n) for n in (24, 48)]
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  system=platform.platform(), python=platform.python_version(),
                  threads={k: os.environ.get(k) for k in
                           ("RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS")},
                  rows=rows,
                  peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")

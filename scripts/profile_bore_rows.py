"""Profile the height subdivision of a single bore on flat and curved stock."""

import argparse
from functools import partial
import hashlib
import itertools
import json
from pathlib import Path
import resource
import subprocess

import numpy as np

import solidgrad._solidgrad
from profile_bicubic_block import profile
from validate_bore_rows import cases
from validate_roof_cuts import model


def hashes(h, x):
    rng = np.random.default_rng(237)
    edit = x.copy()
    edit[3] += 1e-5
    buffers = dict(positions=h.vertices_f64_bytes(), faces=h.triangles_u32_bytes(),
                   normals=h.corner_normals_f64_bytes(), attrs=h.attr_triangles_u32_bytes(),
                   replay=h.evaluate_frozen_f64_bytes(edit), replay_normals=h.evaluate_frozen_normals_f64_bytes(edit),
                   velocity=h.forward_velocities_bytes(3))
    w, z = [rng.standard_normal(len(buffers[key])//8).tobytes() for key in ("positions", "normals")]
    gradient, _ = h.backward_with_normals_bytes(w, z)
    buffers["reverse"] = np.array(gradient).tobytes()
    return {key: hashlib.sha256(value).hexdigest() for key, value in buffers.items()}


def run(output, kernel):
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    report = dict(revision=revision, kernel_revision=kernel or revision,
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=[])
    build = partial(model, circle=True)
    for curved, segments, height in itertools.product((False, True), (24, 48), (1, 2, 4)):
        x = list(cases(False))[1]
        if curved:
            x[1:5] = [1., -.5, 1.8, -1.2]
        data = profile(x, segments, build, height_segments=height)
        h = build(x).capture(x, circle_segments=segments, height_segments=height)
        count = len(h.triangles_u32_bytes())//12
        report["rows"].append(dict(curved=curved, height_segments=height,
                                   mesh_sha256=hashes(h, x), triangles=count, **data))
        report["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
        print(curved, segments, height, data["vertices"], count, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--kernel-revision", help="source of the separately loaded extension")
    args = parser.parse_args()
    run(args.output, args.kernel_revision)

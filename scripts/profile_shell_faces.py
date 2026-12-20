"""Profile the three face selectors on a rotated four-parameter box."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import resource
import subprocess

import solidgrad
import solidgrad._solidgrad
from profile_bicubic_block import profile
from validate_shell_faces import model, stocks


def run(mode):
    x, pose = list(stocks(False))[6]
    try:
        measured = profile(x, 24, lambda params: model(params, pose, 0, mode))
    except solidgrad.CadBuildError as exc:
        measured = dict(error=str(exc))
    return dict(mode=mode, pose=pose, face="left", **measured)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--rounds", type=int, default=1)
    args = parser.parse_args()
    if args.rounds < 1:
        parser.error("--rounds must be positive")
    rows = [run(mode) for _ in range(args.rounds) for mode in ("name", "point", "normal")]
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  system=platform.platform(), python=platform.python_version(),
                  threads={k: os.environ.get(k) for k in
                           ("RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS")},
                  rows=rows, peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")

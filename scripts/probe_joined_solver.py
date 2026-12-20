"""Reproduce ordinary capture refusal and independent plan identity."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from time import perf_counter

import torch

from solidgrad import _solidgrad
from time_joined_replay import inputs
from validate_joined_torch import capture, mixed, part, RES, theta


def header():
    return dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                extension=hashlib.sha256(Path(_solidgrad.__file__).read_bytes()).hexdigest(), torch=torch.__version__)


def baseline(row, n):
    p = part(row["scope"], row["x"], row["shift"])
    x, y = theta(row, row["x"]), theta(row, mixed(row))
    start = perf_counter()
    try:
        p.capture(x, circle_segments=int(n), height_segments=1)
    except _solidgrad.SolidGradError as e:
        error = str(e)
    else:
        raise ValueError("unexpected ordinary admission")
    ordinary = perf_counter()-start
    q = capture(p, x, n)
    start = perf_counter()
    fresh = capture(p, y, n)
    built = perf_counter()-start
    start = perf_counter()
    child = q.trial(y)
    trial = perf_counter()-start
    return dict(error=error, ordinary=ordinary, built=built, trial=trial,
                fresh=q.same_mesh_layout(fresh), retained=q.same_mesh_layout(child),
                signature=fresh.signature == child.signature)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = header()
    data["rows"] = [dict(**row, result={n: baseline(row, n) for n in RES}) for row in inputs()]
    args.output.write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")

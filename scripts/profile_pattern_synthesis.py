"""Repeat the three-bar synthesis timing check from test_gradcheck on fresh captures."""

import argparse
import hashlib
import json
from pathlib import Path
from statistics import median
import subprocess
import sys

import torch

import solidgrad as dc
import solidgrad._solidgrad

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"tests"))
from test_gradcheck import mesh_objective, same_plan_fd


def pattern():
    m = dc.Model()
    width = m.param("bx", 4.)
    pitch = m.param("sp", 7.)
    angle = m.param("ang_deg", 27.)
    tilt = m.param("ax_tilt", .35)
    pivot = m.param("piv_x", 2.5)
    yaw = m.param("yaw_deg", 19.)
    bars = m.cube(width, 3., 2.).linear_pattern((1., 0., 0.), 3, pitch)
    bars = bars.rotate_axis((dc.sin(tilt), .2, dc.cos(tilt)), angle, origin=(pivot, 1.5, 1.))
    return m.compile(bars.rotate_zyx(yaw, 8., -5.))


def run():
    p = pattern()
    rows = []
    for i in range(31):
        x = p.initial_theta(dtype=torch.float64, requires_grad=True)
        v, f, meta = p(x, circle_segments=12, height_segments=1, retain_handle=True)
        mesh_objective(v, f).backward()
        if not i:
            fd = same_plan_fd(meta, f, x.detach(), mesh_objective, h=1e-6)
        error = max(abs(float(g)-float(ref))/max(abs(float(ref)), 1.) for g, ref in zip(x.grad, fd, strict=True))
        ms = meta.backward_timing_ms["synthesis_ms"]
        rows.append(dict(synthesis_ms=ms, scaled_error=error, ok=error < 1e-5 and ms < 10.))
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=run())
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    times = [r["synthesis_ms"] for r in report["rows"]]
    print("first, warm median, maximum", times[0], median(times[1:]), max(times))
    raise SystemExit(int(not all(r["ok"] for r in report["rows"])))

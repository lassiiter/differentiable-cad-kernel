"""Approach both axial tangent planes without changing the 64-segment azimuth."""

import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

import torch

import solidgrad._solidgrad
from validate_torus_difference import operands


def measure(gap, short, subtract):
    # The torus has R=5 and r=2 mm. Positive retained height gives a long arc.
    h = (gap-2) if short else (2-gap)
    m, ring, box = operands((5., 2., -h if subtract else h, 0., 0.), False)
    p = m.compile(ring-box if subtract else ring.intersection(box))
    theta = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, _ = p.forward(theta, circle_segments=64, mesh_dtype=torch.float64)
    a, b, c = v[f.long()].unbind(1)
    volume = (a*torch.cross(b, c, dim=1)).sum()/6
    grad, = torch.autograd.grad(volume, theta)
    alpha = math.acos(-h/2)
    area = (alpha-math.sin(2*alpha)/2) * 4
    expected = 10*math.pi*area
    dh = (-1 if subtract else 1)*20*math.pi*math.sqrt((2-h)*(2+h))
    mesh_error = abs(volume.item()/expected-1)
    dh_error = abs(grad[2].item()/dh-1)
    return dict(outcome="pass" if mesh_error < 0.01 and dh_error < 0.01 else "inaccurate",
                vertices=len(v), faces=len(f), mesh_rel=mesh_error, dh_rel=dh_error,
                dh_exact=dh, dh=grad[2].item())


def main(output):
    rows = []
    for gap in (1., .1, .01, .001, .0001, .00001, 1e-6, 1e-7, 1e-8, 0.):
        for short in (True, False):
            for subtract in (False, True):
                row = dict(gap=gap, short=short, subtract=subtract)
                try:
                    row.update(measure(gap, short, subtract))
                except solidgrad.SolidGradError as exc:
                    row.update(outcome="refused", error=str(exc)[:250])
                rows.append(row)
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=rows)
    output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    counts = {s: sum(r["outcome"] == s for r in rows) for s in ("pass", "inaccurate", "refused")}
    print(counts)
    return not counts["inaccurate"] and all(
        (r["outcome"] == "pass") if r["gap"] >= (1e-7 if r["short"] else .001)
        else (r["outcome"] == "refused") for r in rows)


if __name__ == "__main__":
    sys.exit(0 if main(Path(sys.argv[1])) else 1)

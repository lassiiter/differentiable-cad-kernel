"""Check both radial contact limits at fixed azimuth resolution."""

from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

import torch

import dcad._dcad
from validate_coaxial_torus import program, reference


def measure(gap, inner, reverse):
    C = 3.+gap if inner else 7.-gap
    x = (5., 2., C, 0., 0., 0., 0.)
    p = program(x, reverse)
    theta = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, _ = p.forward(theta, circle_segments=64, mesh_dtype=torch.float64)
    a, b, c = v[f.long()].unbind(1)
    volume = (a*torch.cross(b, c, dim=1)).sum()/6
    grad, = torch.autograd.grad(volume, theta)
    expected, d = reference(x)
    dc = 4*math.pi*C*d
    if not dc:
        return dict(outcome="unexpected_contact", vertices=len(v))
    mesh = abs(volume.item()/expected-1)
    error = abs(grad[2].item()/dc-1)
    return dict(outcome="pass" if mesh < .01 and error < .01 else "inaccurate",
                vertices=len(v), triangles=len(f), mesh_rel=mesh, dc_rel=error,
                dc_ref=dc, dc=grad[2].item())


def main(output):
    rows = []
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(dcad._dcad.__file__).read_bytes()).hexdigest(), rows=rows)
    for gap in (1., .1, .01, .001, .0001, .00001, 1e-6, 1e-7, 1e-8, 0.):
        for inner in (True, False):
            for reverse in (False, True):
                row = dict(gap=gap, inner=inner, reverse=reverse)
                try:
                    row.update(measure(gap, inner, reverse))
                except dcad.DcadError as exc:
                    reason = str(exc)
                    known = "too close to tangency" in reason or "uncertified" in reason
                    row.update(outcome="refused" if known else "unexpected_error", error=reason)
                rows.append(row)
                output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(Counter(r["outcome"] for r in rows))
    return all(r["outcome"] == "pass" or
               (r["outcome"] == "refused" and r["gap"] < (1e-7 if r["inner"] else .001))
               for r in rows)


if __name__ == "__main__":
    sys.exit(0 if main(Path(sys.argv[1])) else 1)

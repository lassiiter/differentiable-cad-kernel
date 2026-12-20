"""Measure exact-mode torus cuts separately from conservative refusal and disjointness."""

import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

import torch

import solidgrad
import solidgrad._solidgrad


def check(scale, tilt, offset, reverse, control):
    m = solidgrad.Model()
    torus = m.torus(5 * scale, 2 * scale)
    if control == "hole":
        # Every vertex has radial distance <= sqrt(8) < 3.
        box = m.cube(*([4 * scale] * 3)).translate(*([-2 * scale] * 3))
    else:
        # The only reachable face is the top. Translation along its normal
        # fixes the signed plane offset independently of the rotation.
        box = (m.cube(30 * scale, 30 * scale, 20 * scale)
               .translate(-15 * scale, -15 * scale, (offset - 20) * scale)
               .rotate(tilt, 0, 0))
    a, b = (box, torus) if reverse else (torus, box)
    p = m.compile(a.intersection(b))
    total = 40 * math.pi**2 * scale**3
    if control:
        fraction = float(control == "contains")
    elif offset == 0:
        fraction = 0.5  # central symmetry
    else:
        assert tilt == 0
        u = offset / 2
        fraction = 0.5 + (math.asin(u) + u * math.sqrt(1 - u*u)) / math.pi
    row = dict(scale=scale, tilt=tilt, offset=offset, reverse=reverse, control=control,
               expected_mm3=total * fraction)
    try:
        v, f, _ = p.forward(p.initial_theta(requires_grad=False), mesh_dtype=torch.float64)
    except solidgrad.CadBuildError as exc:
        msg = str(exc)
        return dict(row, outcome="uncertified" if "uncertified surface-surface" in msg
                    else "other_error", error=msg[:160])
    a, b, c = v[f.long()].unbind(1)
    volume = float((a * torch.cross(b, c, dim=1)).sum() / 6)
    # Mesh volume is only a gross error screen. A true exact result would
    # additionally need STEP validation before it counts as supported.
    good = abs(volume - row["expected_mm3"]) <= 0.02 * row["expected_mm3"]
    if fraction == 0:
        good = len(f) == 0
    return dict(row, outcome="volume_match" if good else "wrong_volume",
                triangles=len(f), mesh_mm3=volume)


def run(path):
    cases = [(angle, 0, None) for angle in (0, 0.00001, 20, 90)]
    cases += [(0, height, None) for height in (-1, 1)]
    # At 20 degrees the support is 5 sin(20 degrees) + 2 < 4.
    cases += [(20, -4, "outside"), (20, 4, "contains"), (0, 0, "hole")]
    rows = [check(scale, tilt, z, rev, control)
            for scale in (0.25, 1, 10) for rev in (False, True)
            for tilt, z, control in cases]
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  extension_sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  torch=torch.__version__, rows=rows)
    Path(path).write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    for group in (False, True):
        subset = [r["outcome"] for r in rows if bool(r["control"]) == group]
        print("controls" if group else "cuts", {k: subset.count(k) for k in sorted(set(subset))})
    return all(r["outcome"] == ("volume_match" if r["control"] or r["tilt"] == 0 else "uncertified")
               for r in rows)


if __name__ == "__main__":
    sys.exit(0 if run(sys.argv[1]) else 1)

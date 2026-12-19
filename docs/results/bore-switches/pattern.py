"""Recheck the pattern synthesis timing assertion in tests/test_gradcheck.py."""

import hashlib
import json
from pathlib import Path
import sys

sys.path.insert(0, "tests")
from test_gradcheck import dc, torch, mesh_objective
import dcad._dcad


def measure():
    m4 = dc.Model()
    bx = m4.param("bx", 4.0)
    sp = m4.param("sp", 7.0)
    ang = m4.param("ang_deg", 27.0)
    ax_tilt = m4.param("ax_tilt", 0.35)
    piv_x = m4.param("piv_x", 2.5)
    yaw = m4.param("yaw_deg", 19.0)
    bars = (
        m4.cube(bx, 3.0, 2.0)
        .linear_pattern((1.0, 0.0, 0.0), 3, sp)
        .rotate_axis((dc.sin(ax_tilt), 0.2, dc.cos(ax_tilt)), ang, origin=(piv_x, 1.5, 1.0))
        .rotate_zyx(yaw, 8.0, -5.0)
    )
    p4 = m4.compile(bars)
    th4 = p4.initial_theta(dtype=torch.float64, requires_grad=True)
    v4, f4, meta4 = p4(th4, circle_segments=12, height_segments=1, retain_handle=True)
    loss4 = mesh_objective(v4, f4)
    loss4.backward()
    return dict(ms=meta4.backward_timing_ms['synthesis_ms'], gradient=th4.grad.tolist())


if __name__ == "__main__":
    report = dict(sha256=hashlib.sha256(Path(dcad._dcad.__file__).read_bytes()).hexdigest(),
                  rows=[measure() for _ in range(21)])
    Path(sys.argv[1]).write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")

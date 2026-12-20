"""Fresh, frozen and reverse checks on the adaptive side of axial refinement."""

import hashlib
import json
from pathlib import Path
import subprocess
import sys

import numpy as np

import solidgrad._solidgrad
from validate_axial_gradients import check_program
from validate_torus_difference import operands


def analytic(p, x, above):
    """Differentiate the sampled circular arc and the two rigid rotations."""
    R, r, h, ax, ay = x
    n = 32
    handle = p.capture(x, circle_segments=n)
    pts = np.frombuffer(handle.vertices_f64_bytes(), np.float64).reshape(-1, 3)
    m = len(pts)//n - 1
    fraction = np.repeat(np.linspace(-1., 1., m+1), n)[:, None]
    u = np.tile(np.arange(n)*2*np.pi/n, m+1)
    v = (1 if not above else -1)*np.pi/2 + fraction*np.arccos(h/r)
    z = np.array([0., 0., 1.])
    ray = np.column_stack((np.cos(u), np.sin(u), np.zeros_like(u)))
    tube = np.cos(v)*ray + np.sin(v)*z
    tangent = r*(np.cos(v)*z - np.sin(v)*ray)
    span = np.sqrt((r-h)*(r+h))
    a, b = np.radians([ax, ay])
    rx = np.array([[1., 0., 0.], [0., np.cos(a), -np.sin(a)], [0., np.sin(a), np.cos(a)]])
    ry = np.array([[np.cos(b), 0., np.sin(b)], [0., 1., 0.], [-np.sin(b), 0., np.cos(b)]])
    pose = (ry @ rx).T
    placed = (R*ray + r*tube) @ pose
    expected = [ray @ pose, (tube + tangent*fraction*h/(r*span)) @ pose,
                (-tangent*fraction/span) @ pose, np.cross(ry[:, 0], placed)*np.pi/180,
                np.cross([0., 1., 0.], placed)*np.pi/180]
    errors = []
    for i, ref in enumerate(expected):
        native = np.frombuffer(handle.forward_velocities_bytes(i, 1e-6), np.float64)
        errors.append(float(np.max(np.abs(native.reshape(-1, 3)-ref))))
    return dict(rows=m, position=float(np.max(np.abs(pts-placed))), velocities=errors)


def run(output):
    rows = []
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=rows)
    for gap in (0.1, 0.01, 0.001):
        for above in (False, True):
            x = (5., 2., gap-2., 35., -25.)
            m, ring, box = operands(x, above)
            p = m.compile(ring-box)
            row = dict(x=x, above=above, ok=False)
            try:
                row.update(check_program(p, x, -1, [1e-5/2**i for i in range(7)]))
                row["analytic"] = analytic(p, x, above)
                row["analytic_ok"] = max(row["analytic"]["velocities"]) < 1e-6
                row["ok"] = row["ok"] and row["analytic_ok"]
            except Exception as exc:
                row.update(error=repr(exc))
            rows.append(row)
            output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(sum(r["ok"] for r in rows), "of", len(rows))
    return all(r["ok"] for r in rows)


if __name__ == "__main__":
    sys.exit(0 if run(Path(sys.argv[1])) else 1)

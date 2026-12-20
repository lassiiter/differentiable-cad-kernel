"""Measure support residuals on both branches as the drill approaches perpendicular."""

import argparse
import json
import math
from pathlib import Path
import tempfile

import torch

import solidgrad as dc
from probe_cross_drill import header
from probe_cross_drill_motion import measure, valid


def angles():
    yield 0.
    for a in (1e-13, 1e-11, 1e-9, 1e-7, 5e-7, 2e-6):
        yield a
        yield -a


def sample(angle, path):
    c, s = math.cos(angle), math.sin(angle)
    m = dc.Model()
    r = m.param("drill", 1.5)
    stock = m.cylinder(5., 16., segments=48)
    tool = m.cylinder(r, 20., segments=48).rotate(0., 90.-math.degrees(angle), 0.)
    p = m.compile(stock-tool.translate(-10.*c, .35, 8.-10.*s))
    t = p.initial_theta(dtype=torch.float64)
    row = dict(radians=angle)
    try:
        p.export_step(t, path)
        row["direct_bytes"] = path.stat().st_size
    except Exception as exc:
        row["direct_error"] = repr(exc)[:500]
    try:
        v, f, normals, a, _, meta = p.forward_with_normals(
            t, circle_segments=48, height_segments=1, mesh_dtype=t.dtype, retain_handle=True)
        v = v.detach()
        row.update(oriented=valid(measure(v, f, normals.detach(), a)), vertices=len(v),
                   topology=meta.signature.vertices)
        # For the ungraded, one-row stock, the only nodes between
        # z = 1 and z = 15 belong to the two intersection curves.
        x, y, z = v[(v[:, 2]-8.).abs() < 7.].T
        row.update(trim=len(x), positive=int((x > 0.).sum()), negative=int((x < 0.).sum()),
                   stock_mm=float((torch.hypot(x, y)-5.).abs().max()),
                   drill_mm=float((torch.hypot(y-.35, (z-8.)*c-x*s)-1.5).abs().max()))
        try:
            row["retained_bytes"] = len(meta.handle.export_step_bytes())
        except Exception as exc:
            row["retained_error"] = repr(exc)[:500]
    except Exception as exc:
        row["error"] = repr(exc)[:500]
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as work:
        rows = [sample(angle, Path(work)/"tilt.step") for angle in angles()]
    args.output.write_text(json.dumps(dict(**header(), rows=rows),
                                      allow_nan=False, separators=(",", ":"))+"\n")
    for row in rows:
        print(row["radians"], row.get("stock_mm"), row.get("drill_mm"),
              "direct_bytes" in row, "retained_bytes" in row)

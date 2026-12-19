"""Probe ties of interior cap and drill intervals at constant sample counts."""

import argparse
from itertools import product
import json
import math
from pathlib import Path

from scipy.optimize import brentq
import torch

from probe_cross_drill_motion import measure, valid, vectors
from validate_oblique_motion import header, model


def tie():
    # Equal angular midpoints in the +X stock chart. The drill
    # intervals are uniform near the top, away from the extra seam.
    dy = 1.5*math.sin(math.tau/88)
    return brentq(lambda y: math.asin(y/5)+math.asin((y+dy)/5)-math.tau/158, 0., .1)


def configurations(perpendicular):
    angles = (0.,) if perpendicular else (0., -30., 30.)
    for tilt, sign, side in product(angles, (1, -1), (1, -1)):
        yield [5., 1.5, side*tie(), 8., 19., 13., -2., tilt], sign


@torch.no_grad()
def run(x, sign):
    p = model(x, sign)
    t = p.initial_theta(dtype=torch.float64)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=48, height_segments=1,
                                      mesh_dtype=t.dtype, retain_handle=True)

    v, f, m, a, _, meta = sample(t)
    handle = meta.handle
    row = dict(x=x, sign=sign, mesh=measure(v, f, m, a), edits=[])
    for i, h in product((1, 2), (5e-6, -5e-6, 1e-6, -1e-6)):
        u = t.clone()
        u[i] += h
        e = dict(parameter=i, delta=h)
        row["edits"].append(e)
        try:
            w, g, n, b, _, other = sample(u)
            e.update(signature=meta.signature == other.signature,
                     layout=handle.same_mesh_layout(other.handle),
                     mesh=valid(measure(w, g, n, b)))
            fv = vectors(handle.evaluate_frozen_f64_bytes(u.tolist()))
            fn = vectors(handle.evaluate_frozen_normals_f64_bytes(u.tolist()))
            e["replay"] = valid(measure(fv, f, fn, a))
            if f.shape == g.shape:
                e["changed_triangles"] = int((f != g).any(1).sum())
            if v.shape == w.shape:
                e["position"] = float((fv-w).abs().max())
        except Exception as exc:
            e["error"] = repr(exc)[:300]
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--perpendicular", action="store_true")
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    for x, sign in configurations(args.perpendicular):
        r = run(x, sign)
        data["rows"].append(r)
        print(x[-1], sign, x[2], sum(e.get("layout", False) for e in r["edits"]), flush=True)
    args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")

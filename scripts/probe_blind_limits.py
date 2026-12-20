"""Explore floor depth at both ends of the one-opening regime."""

import argparse
from collections import Counter
from itertools import product
import json
import math
from pathlib import Path
import tempfile

import cadquery as cq
from scipy.optimize import minimize_scalar
import torch

import solidgrad as dc
from probe_blind_drill import build, header, measure, quality, valid
from validate_cross_drill import topology
from validate_oblique_motion import integral


def depth_limit(y, tilt, big=5., r=1.5):
    # At fixed lateral coordinate y + r sin(phi), the smaller of
    # the positive exit station and the negated entry station has
    # |sin(tilt)| r cos(phi) subtracted from the stock half-chord.
    # Use the side closer to the stock edge and include the endpoints.
    c, s = math.cos(math.radians(tilt)), abs(math.sin(math.radians(tilt)))

    def limit(phi):
        return (math.sqrt(big*big-(abs(y)+r*math.sin(phi))**2)-s*r*math.cos(phi))/c

    result = minimize_scalar(limit, bounds=(0., math.pi/2), method="bounded", options=dict(xatol=1e-13))
    assert result.success
    return float(min(result.fun, limit(0.), limit(math.pi/2)))


def cases():
    for tilt, y, sign in product((0., -30., 30.), (0., .35), (1, -1)):
        limit = depth_limit(y, tilt)
        for end, margin in product((-1, 1), (.5, .05, .001, 0., -.01)):
            yield dict(tilt=tilt, y=y, sign=sign, end=end, margin=margin,
                       limit=limit, floor=end*(limit-margin))


def run(row, path):
    tilt, y, sign, floor = (row[k] for k in ("tilt", "y", "sign", "floor"))
    # The half-through formula applies up to first contact. Beyond it
    # the formula is only an extrapolation for diagnosing partial arcs.
    full = integral(5., 1.5, y, tilt)
    expected = row["extrapolated"] = (400*math.pi+full["volume"])/2-2.25*math.pi*floor
    c, s = math.cos(math.radians(tilt)), math.sin(math.radians(tilt))
    try:
        cutter = cq.Solid.makeCylinder(1.5, 10.+floor, (-10.*sign*c, y, 8.-10.*sign*s), (sign*c, 0., sign*s))
        row["occt"] = measure(cq.Solid.makeCylinder(5., 16.).cut(cutter), expected)
    except Exception as exc:
        row["occt"] = dict(error=repr(exc)[:300])
    p = build(tilt, y, sign, floor)
    t = p.initial_theta(dtype=torch.float64)
    for key in ("direct", "capture"):
        result = row[key] = {}
        try:
            if key == "direct":
                p.export_step(t, path)
            else:
                v, f, m, a, _, meta = p.forward_with_normals(
                    t, circle_segments=48, height_segments=1, mesh_dtype=t.dtype, retain_handle=True)
                result["mesh"] = quality(v.detach(), f, m.detach(), a)
                result["closed_oriented"] = valid(result["mesh"])
                result["seeding"] = meta.handle.analytical_seeding_stats()
                path.write_bytes(meta.handle.export_step_bytes())
            shape, = cq.importers.importStep(str(path)).vals()
            result["step"] = measure(shape, expected)
            result["shared"] = topology(path.read_bytes())
        except dc.SolidGradError as exc:
            result["refusal"] = str(exc)[:300]
        except Exception as exc:
            result["error"] = repr(exc)[:300]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as work:
        for row in cases():
            run(row, Path(work)/"depth.step")
            data["rows"].append(row)
            args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
    print(Counter((r["margin"], r["capture"].get("closed_oriented"),
                   r["direct"].get("step", {}).get("ok")) for r in data["rows"]))

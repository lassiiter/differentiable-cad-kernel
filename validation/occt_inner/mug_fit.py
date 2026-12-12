"""Fit a seven-coordinate mug using mass properties, area and extents."""
import json
from pathlib import Path
import sys

import numpy as np
import torch

from models import environment, exact, moments, serialize, SCRATCH
from mug import build, PARAM, TRIALS
import operations
from operations import attempt
from pocket_fit import solve_model
from port_fit import compare

SCALE = np.array([1e5, 5., 5., 40., 800., 10., 50., 800., 10., 800., 5e4, 100., 80., 90.])
BOUNDS = ([30., 78., 3., 3., 15., 4., 7.], [50., 110., 7., 9., 26., 11., 16.])
STARTS = [[35., 83., 6., 4., 18., 10., 9.], [45., 98., 4., 8., 25., 6., 15.]]
EDIT = np.array([-3., 5., .5, 1., -2., 1., 2.])
LIMIT = .05


def reference(x):
    return build("fit", x, False)


def observe(x):
    s = reference(x)
    b = s.BoundingBox()
    return np.r_[exact(s), s.Area(), b.xlen, b.ylen, b.zlen]


def measure(model, t, segments):
    v, f, _ = model(t, circle_segments=segments, height_segments=2, mesh_dtype=torch.float64)
    a, b, c = v[f.long()].unbind(1)
    area = torch.linalg.vector_norm(torch.linalg.cross(b-a, c-a), dim=1).sum()/2
    return torch.cat([moments(v, f), area[None], v.amax(0)-v.amin(0)])


def solve(start, observations, method, path, segments):
    m = build("fit", start, True) if method == "dcad" else None
    row = solve_model(m, start, observations, observe, BOUNDS, segments,
                      measurement=measure, scale=SCALE)
    if m:
        for k, x in [("fit", row["prediction"]), ("edit", row["prediction"]+EDIT)]:
            row[k] = attempt(lambda: compare(m, x, path, reference))
            row["ok"] &= row[k]["ok"]
    return row


if __name__ == "__main__":
    out = Path(sys.argv[1])
    segments = operations.SEGMENTS = int(sys.argv[2])
    withheld = np.array(TRIALS["base"])
    target = observe(withheld)
    cases = []
    for start in STARTS:
        for method in sys.argv[3:] or ["dcad", "occt"]:
            assert method in ("dcad", "occt")
            row = attempt(lambda: solve(start, target, method, SCRATCH/f"{out.stem}.step", segments))
            row.update(start=start, method=method)
            if "prediction" in row:
                row["error_mm"] = abs(row["prediction"]-withheld)
                row["ok"] &= bool((row["error_mm"] <= LIMIT).all())
            print(method, row["ok"], row.get("error_mm", row.get("exception")), flush=True)
            cases.append(row)
            data = dict(environment=environment(), cases=cases, parameters=PARAM, segments=segments,
                        withheld=withheld, target=target, scale=SCALE, bounds=BOUNDS,
                        limit_mm=LIMIT, edit=EDIT)
            out.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in cases)))

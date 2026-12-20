"""Fit six observable dimensions. Independently test the seventh, hidden tool coordinate."""
import json
from pathlib import Path
import sys

import solidgrad
import numpy as np

from models import SCRATCH, environment, exact, serialize
from operations import attempt
from pocket_fit import SCALE, solve_model
from port_fit import compare
import window_pose

PARAM = ["height", "wall", "half_width", "depth", "mid_offset", "yaw_deg"]
BOUNDS = ([17., 1., 1., 3., -1.5, 15.], [26., 2.8, 4.5, 8., 1.5, 75.])
STARTS = [[18., 2.6, 1.8, 7., -1.1, 25.], [24., 1.3, 4., 4., 1.3, 62.]]
LIMIT = [.005, .005, .025, .05, .01, .05]
EDIT = np.array([2., .2, .4, -.5, -.8, -25.])


def program(z):
    m = solidgrad.Model()
    h, t, b, d, shift, yaw = [m.param(k, float(v)) for k, v in zip(PARAM, z)]
    stock = m.cylinder(16., h).shell(t)
    tool = m.cube(12., 2*b, d).translate(8., -b, (h-d)/2+shift)
    return m.compile(stock - tool.rotate(0., 0., yaw))


def ref(z):
    # The OCCT construction deliberately uses a different overtravel.
    return window_pose.build("hollow", np.insert(z, 3, 10.), False)


def observe(z):
    s = ref(z)
    return np.r_[exact(s), s.Area()]


def solve(start, target, method, path):
    m = program(start) if method == "dcad" else None
    row = solve_model(m, start, target, observe, BOUNDS, 192)
    if m:
        for key, x in [("fit", row["prediction"]), ("edit", row["prediction"]+EDIT)]:
            row[key] = compare(m, x, path, ref)
            row["ok"] &= row[key]["ok"]
    return row


def invisible(z, path):
    m = window_pose.build("hollow", np.insert(z, 3, 8.), True)
    return [compare(m, np.insert(z, 3, x), path, lambda q: ref(np.delete(q, 3)))
            for x in (6., 8., 11.)]


if __name__ == "__main__":
    out = Path(sys.argv[1])
    path = SCRATCH/f"{out.stem}.step"
    withheld = np.array([21.5, 2.15, 2.8, 5.8, .45, 43.])
    target = observe(withheld)
    cases = []
    hidden = invisible(withheld, path)
    for start in STARTS:
        for method in ("dcad", "occt"):
            row = attempt(lambda: solve(start, target, method, path))
            row.update(start=start, method=method)
            if "prediction" in row:
                row["error"] = abs(row["prediction"]-withheld)
                row["ok"] &= bool((row["error"] <= LIMIT).all())
            print(method, row["ok"], row.get("error", row.get("exception")), flush=True)
            cases.append(row)
            data = dict(environment=environment(), cases=cases, parameters=PARAM, segments=192,
                        withheld=withheld, target=target, scale=SCALE, bounds=BOUNDS,
                        limits_mm_deg=LIMIT, edit=EDIT, hidden=hidden)
            out.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in cases+hidden)))

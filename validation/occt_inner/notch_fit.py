"""Fit a two-cap notch in hollow stock using mass properties from OCCT."""
import json
from pathlib import Path
import sys

import numpy as np

from models import SCRATCH, environment, exact, serialize
from notch_yaw import PARAM, build
from operations import attempt
from pocket_fit import SCALE, solve_model
from port_fit import compare

BOUNDS = ([12., 1., 1., 6., -90.], [26., 3.5, 4.5, 11., 90.])
STARTS = [[14., 2.9, 1.8, 7., 14.], [23., 1.4, 3.7, 10.7, 66.]]
LIMIT = [.005, .005, .02, .03, .02]
EDIT = np.array([1.5, -.25, .5, -.8, 25.])


def ref(z):
    return build("hollow", z, False)


def observe(z):
    s = ref(z)
    return np.r_[exact(s), s.Area()]


def solve(start, target, method, path):
    m = build("hollow", start, True) if method == "dcad" else None
    row = solve_model(m, start, target, observe, BOUNDS, 192)
    if m:
        for key, x in [("fit", row["prediction"]), ("edited", row["prediction"] + EDIT)]:
            row[key] = compare(m, x, path, ref)
            row["ok"] &= row[key]["ok"]
    return row


if __name__ == "__main__":
    out = Path(sys.argv[1])
    withheld = np.array([18.5, 2.15, 2.8, 9.4, 38.])
    target = observe(withheld)
    cases = []
    for start in STARTS:
        for method in ("dcad", "occt"):
            row = attempt(lambda: solve(start, target, method, SCRATCH/f"{out.stem}.step"))
            row.update(start=start, method=method)
            if "prediction" in row:
                row["error"] = abs(row["prediction"]-withheld)
                row["ok"] &= bool((row["error"] <= LIMIT).all())
            print(method, row["ok"], row.get("error", row.get("exception")), flush=True)
            cases.append(row)
            data = dict(environment=environment(), cases=cases, parameters=PARAM, segments=192,
                        withheld=withheld, target=target, scale=SCALE, bounds=BOUNDS,
                        limits_mm_deg=LIMIT, edit=EDIT)
            out.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in cases)))

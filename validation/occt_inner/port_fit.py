"""Recover a hollow box with a round opening in one wall from independent OCCT moments and area."""
import json
from pathlib import Path
import sys

import cadquery as cq
import numpy as np

from ports import build, PARAM
from fixtures import boundary
from models import SCRATCH, environment, exact, serialize
from operations import attempt, mesh_check, step_check
from pocket_fit import solve_model, SCALE

NAMES = PARAM
BOUNDS = ([12., 1., 2., -6.], [25., 3.5, 6., 6.])
STARTS = [[13.5, 3.1, 2.75, -4.], [22., 1.4, 5.6, 5.]]
LIMIT = [.005, .005, .01, .01]


def ref(z):
    return build("box_round_open", z, False)


def observe(z):
    s = ref(z)
    return np.r_[exact(s), s.Area()]


def compare(m, z, path, ref=ref):
    s = ref(z)
    mesh = mesh_check(m, z, s)
    step = step_check(m, z, path, s)
    obj = cq.importers.importStep(str(path)).val()
    a, b = boundary(s, obj), boundary(obj, s)
    return dict(x=z, step=step, mesh=mesh, forward=a, reverse=b,
                ok=mesh["ok"] and step["ok"] and max(a["max_mm"], b["max_mm"]) < 1e-6)


def solve(start, target, method, path):
    m = build("box_round_open", start, True) if method == "dcad" else None
    row = solve_model(m, start, target, observe, BOUNDS, 192)
    if m:
        for k, delta in [("fit", np.zeros(4)), ("edit", np.array([1., -.2, .6, -2.]))]:
            row[k] = compare(m, row["prediction"]+delta, path)
            row["ok"] &= row[k]["ok"]
    return row


if __name__ == "__main__":
    out = Path(sys.argv[1])
    withheld = np.array([17.5, 1.9, 4.6, 2.2])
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
            data = dict(environment=environment(), cases=cases, parameters=NAMES, segments=192,
                        withheld=withheld, target=target, scale=SCALE, bounds=BOUNDS, limits_mm=LIMIT)
            out.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in cases)))

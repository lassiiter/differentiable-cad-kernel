"""Recover a hollow perforated plate from independent OCCT moments and area."""
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np

from fixtures import boundary
from models import SCRATCH, environment, exact, serialize
from operations import attempt, mesh_check, step_check
from pocket_fit import solve_model, SCALE

NAMES = ["radius", "height", "wall", "cx", "cy"]
BOUNDS = ([2., 10., .7, -5., -3.], [7., 19., 2., 5., 3.])
STARTS = [[3.25, 11., 1.8, -4., 2.], [6.4, 17., .95, 4., -2.7]]
LIMIT = [.01, .005, .005, .01, .01]


def native(start):
    m = solidgrad.Model()
    r, h, t, x, y = [m.param(k, v) for k, v in zip(NAMES, start)]
    perforated = m.sketch().rect(-19., -15., 38., 30.).circle_hole(x, y, r).extrude(h)
    return m.compile(perforated.shell(t))


def ref(z):
    r, h, t, x, y = map(float, z)

    def solid(d):
        a = cq.Solid.makeBox(38-2*d, 30-2*d, h-2*d, (-19+d, -15+d, d))
        return a.cut(cq.Solid.makeCylinder(r+d, h+2, (x, y, -1)))

    s = solid(0).cut(solid(t))
    assert s.isValid() and len(s.Solids()) == 1 and len(s.Shells()) == 2
    return s


def observe(z):
    s = ref(z)
    return np.r_[exact(s), s.Area()]


def compare(m, z, path):
    s = ref(z)
    mesh = mesh_check(m, z, s)
    step = step_check(m, z, path, s)
    obj = cq.importers.importStep(str(path)).val()
    a, b = boundary(s, obj), boundary(obj, s)
    return dict(x=z, step=step, mesh=mesh, forward=a, reverse=b,
                ok=mesh["ok"] and step["ok"] and max(a["max_mm"], b["max_mm"]) < 1e-6)


def solve(start, target, method, path):
    m = native(start) if method == "dcad" else None
    row = solve_model(m, start, target, observe, BOUNDS, 192)
    if m:
        for k, delta in [("fit", np.zeros(5)), ("edit", np.array([.6, 1., -.2, -2., 1.]))]:
            row[k] = compare(m, row["prediction"]+delta, path)
            row["ok"] &= row[k]["ok"]
    return row


if __name__ == "__main__":
    out = Path(sys.argv[1])
    withheld = np.array([5.35, 13.8, 1.32, 1.8, -.7])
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

"""Independent OCCT central differences for all five composed parameters."""

import json
from pathlib import Path
import sys
from time import perf_counter

import solidgrad
import numpy as np

from geometry import central
from models import LABELS, UNITS, environment, exact, measure, serialize
from operations import LIMITS
from pose import NAMES, SIZES, shape

STEPS = [1e-4, 5e-5]


def run(case):
    x = np.array([SIZES[case], 3.5, 24., 1.1, .42])
    m = solidgrad.Model()
    p = m.compile(shape(case, [m.param(k, v) for k, v in zip(NAMES, x)], m))
    values = {}
    for n in [48, 96, 256]:
        obs, jac = measure(p, x, n, True)
        values[n] = dict(moments=obs, jac=jac)
    values["combined"] = {key: (4*values[96][key]-values[48][key])/3 for key in ("moments", "jac")}
    checks = []
    for h in STEPS:
        fd = central(lambda z: exact(shape(case, z)), x, h)
        row = dict(h=h, fd=fd)
        for n, v in values.items():
            lim = LIMITS["occt"]
            ratio = abs(v["jac"]-fd)/(lim["atol"]*UNITS[:, None]+lim["rtol"]*abs(fd))
            row[n] = dict(worst=ratio.max(), failures=np.argwhere(ratio > 1),
                          ok=bool((ratio <= 1).all()))
        checks.append(row)
    return dict(x=x, reference=exact(shape(case, x)), native=values, checks=checks,
                ok=all(c["combined"]["ok"] and c[256]["ok"] for c in checks))


def main(path):
    data = dict(environment=environment(), parameters=NAMES, units=UNITS,
                observables=LABELS, limits=LIMITS["occt"], cases={})
    for case in SIZES:
        begin = perf_counter()
        row = run(case)
        row["seconds"] = perf_counter()-begin
        data["cases"][case] = row
        print(case, row["ok"], [max(c[k]["worst"] for c in row["checks"])
                                  for k in (48, 96, 256, "combined")], flush=True)
        path.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n",
                        encoding="utf8")
    assert all(r["ok"] for r in data["cases"].values())


if __name__ == "__main__":
    main(Path(sys.argv[1]))

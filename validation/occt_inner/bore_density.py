"""Concentric and off-axis bores with a wide range of relative rim densities."""
from math import pi
from pathlib import Path
import json
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from port_notch import attempt, environment, run, serialize, SCRATCH
from trim_fields import check_model

PARAM = ["outer", "bore", "height"]


def make(offset, x, native):
    if native:
        m = solidgrad.Model()
        r, b, h = [m.param(k, float(v)) for k, v in zip(PARAM, x)]
        tool = m.cylinder(b, h+4.).translate(offset, 0., -2.)
        return m.compile(m.cylinder(r, h)-tool)
    r, b, h = map(float, x)
    ref = (cq.Workplane("XY").circle(r).extrude(h).faces(">Z").workplane()
           .center(offset, 0.).hole(2*b).val())
    assert ref.isValid()
    return ref


def exact(offset, z):
    r, b, h = z
    base = pi*(r*r-b*b)
    return torch.stack([h*base, 2*(base+pi*(r+b)*h), -pi*b*b*offset/base, h*0., h/2])


def test(offset, x, path):
    row = run(offset, x, path, make, exact)
    model = make(offset, x, True)
    field = check_model(dict(kind="bore", x=x), 128, "roundoff", model, PARAM)
    row["field"] = field
    row["ok"] &= field["ok"]
    return row


if __name__ == "__main__":
    out = Path(sys.argv[1])
    data = dict(environment=environment(), parameters=PARAM, cases={})
    for d in (0., 4.):
        for b in (1.2, 5.4, 11.5):
            key = f"{d}_{b}"
            z = np.array([18., b, 16.])
            row = attempt(lambda: test(d, z, SCRATCH/f"{out.stem}_{key}.step"))
            row.update(offset=d, x=z)
            data["cases"][key] = row
            print(key, row["ok"], row.get("exception"), row.get("field", {}).get("counts"),
                  [k for k, v in row.items() if isinstance(v, dict) and not v.get("ok")])
            out.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(q["ok"] for q in data["cases"].values())))

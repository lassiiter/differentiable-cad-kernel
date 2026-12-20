"""Rotate only the cutting tool. Compare with rotating a finished OCCT part."""
import json
from pathlib import Path
import sys

import solidgrad
import numpy as np
import torch

import port_notch as slot
from ports import LIMIT, SCALE, SCRATCH, attempt, environment, serialize

PARAM = slot.PARAM + ["yaw_deg"]


def build(kind, z, native):
    if not native:
        s = slot.build(kind, z[:4], False).rotate((0., 0., 0.), (0., 0., 1.), z[4])
        assert s.isValid() and len(s.Solids()) == 1
        return s
    m = solidgrad.Model()
    h, t, b, left, angle = [m.param(k, float(v)) for k, v in zip(PARAM, z)]
    stock = m.cylinder(16., h)
    if kind == "hollow":
        stock = stock.shell(t)
    tool = m.cube(12., 2*b, h+4.).translate(left, -b, -2.).rotate(0., 0., angle)
    return m.compile(stock - tool)


def formula(kind, z):
    v, area, cx, _, cz = slot.formula(kind, z[:4])
    a = torch.deg2rad(z[4])
    return torch.stack([v, area, cx*torch.cos(a), cx*torch.sin(a), cz])


if __name__ == "__main__":
    out = Path(sys.argv[1])
    data = dict(environment=environment(), parameters=PARAM, scale=SCALE, limits=LIMIT,
                segments=192, cases={})
    for i, angle in enumerate([29., -74., 150.]):
        for kind in ("solid", "hollow"):
            x = np.array([18., 2.25, 2.5, 10., angle])
            key = f"{kind}{i}"
            path = SCRATCH / f"{out.stem}_{key}.step"
            r = attempt(lambda: slot.run(kind, x, path, build, formula))
            r["x"] = x
            data["cases"][key] = r
            print(key, [r.get(k, {}).get("ok") for k in ("step", "mesh", "boundary", "gradient")],
                  r.get("exception", r.get("gradient", {}).get("exception", ""))[:180], flush=True)
            out.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))

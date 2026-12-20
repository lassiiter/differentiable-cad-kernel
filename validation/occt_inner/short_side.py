"""A short vertical tangent edge next to a circular shoulder."""
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from port_notch import run, SCRATCH, attempt, environment, serialize, LIMIT, SCALE
import trim_fields

NAMES = ["width", "depth", "height", "inset", "drop"]
BASE = [45.80244976870581, 32.90401593316443, 35.64152880768148,
        15.477352332722747, 35.591528807681485]


def build(kind, t, native):
    w, d, h, u, v = t
    if native:
        m = solidgrad.Model()
        w, d, h, u, v = [m.param(k, float(x)) for k, x in zip(NAMES, t)]
    x, z = w/2, h-v
    r = (u*u+v*v)/(2*u)
    if native:
        part = (m.sketch(origin=(0, d/2, 0), y_dir=(0, 0, 1))
                .move_to(-x, 0).line_to(x, 0).line_to(x, h).line_to(-x+u, h)
                .arc_to(-x, z, center=(r-x, z), ccw=True).close().extrude(d))
        if kind == "turned":
            part = part.rotate(23., 0., 0.)
        return m.compile(part)
    assert 0 < u < v < h and u < w
    foot = cq.Solid.makeBox(w, d, z, (-x, -d/2, 0))
    straight = cq.Solid.makeBox(w-u, d, v, (-x+u, -d/2, z))
    wing = cq.Solid.makeBox(u, d, v, (-x, -d/2, z))
    tool = cq.Solid.makeCylinder(r, d+2, (r-x, -d/2-1, z), (0, 1, 0))
    result = foot.fuse(straight, wing.intersect(tool)).clean()
    if kind == "turned":
        result = result.rotate((0., 0., 0.), (1., 0., 0.), 23.)
    assert result.isValid() and len(result.Solids()) == len(result.Shells()) == 1
    return result


def formula(kind, t):
    w, d, h, u, v = t
    r = (u*u+v*v)/(2*u)
    theta = torch.asin(v/r)
    loss = r*v-((r-u)*v+r*r*theta)/2
    a = w*h-loss
    length = 2*(w+h)+r*theta-u-v
    cx = ((w/2-r)*loss+v**3/6)/a
    cz = (w*h*h/2-(h-v)*loss-r*v*v/2+(r**3-(r-u)**3)/3)/a
    angle = torch.deg2rad(h.new_tensor(23. if kind == "turned" else 0.))
    return torch.stack([a*d, 2*a+d*length, cx, -cz*angle.sin(), cz*angle.cos()])


if __name__ == "__main__":
    out = Path(sys.argv[1])
    data = dict(environment=environment(), parameters=NAMES, scale=SCALE, limits=LIMIT,
                field_limit=trim_fields.LIMIT, seed=trim_fields.SEED, cases={})
    for kind in ("plain", "turned"):
        for length in (.002, .01, .05, .09, .11, .5):
            z = np.array(BASE)
            if length != .05:
                z[2] = z[4]+length
            key = f"{kind}_{length:g}"
            path = SCRATCH/f"{out.stem}_{key}.step"
            row = attempt(lambda: run(kind, z, path, build, formula, 192))
            field = attempt(lambda: trim_fields.check_model(dict(kind=kind, x=z), 96, "roundoff",
                                                           build(kind, z, True), NAMES))
            row.update(x=z, field=field, ok=row["ok"] and field["ok"])
            print(key, row["ok"], row.get("exception", "")[:150],
                  {k: str(v.get("exception", v["ok"]))[:94] for k, v in row.items()
                   if isinstance(v, dict) and not v["ok"]})
            data["cases"][key] = row
            out.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))

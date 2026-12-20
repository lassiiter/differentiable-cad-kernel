"""Sharp rectangular Boolean openings before and after a rigid rotation."""
import json
from pathlib import Path
import sys

import solidgrad
import numpy as np
import torch

from bore_grad import check_model, LIMIT, SCALE
from models import environment, serialize
from openings import NAMES, X, compare, reference
from operations import attempt

AXIS = (1., -2., 3.)
PARAMS = NAMES[:5] + ["angle"]
Z = np.r_[X[:5], 31.]


def build(pair, before):
    m = solidgrad.Model()
    h, w, l, x, y, angle = [m.param(k, float(v)) for k, v in zip(PARAMS, Z)]
    body = m.cube(48., 32., h).translate(-24., -16., 0.)
    tools = [m.cube(w, l, h+4.).translate(x-w/2, y-l/2, -2.)]
    if pair:
        tools.append(m.cube(8., 12., h+4.).translate(6., -8., -2.))
    if before:
        body = body.rotate_axis(AXIS, angle)
    for tool in tools:
        body = body - (tool.rotate_axis(AXIS, angle) if before else tool)
    return m.compile(body if before else body.rotate_axis(AXIS, angle))


def exact(pair, t):
    h, w, l, x, y, angle = t.unbind()
    cap = 48*32 - w*l - 96*pair
    area = 2*cap + 2*h*(48+32+w+l+20*pair)
    c = torch.stack([(-x*w*l-960*pair)/cap, (-y*w*l+192*pair)/cap, h/2])
    u = t.new_tensor(AXIS)
    u = u/u.norm()
    a = torch.deg2rad(angle)
    center = c*a.cos() + torch.linalg.cross(u,c)*a.sin() + u*u.dot(c)*(1-a.cos())
    return torch.cat([torch.stack([cap*h, area]), center])


def run(pair, before):
    p = build(pair, before)
    kind = "pair" if pair else "boolean"
    def expand(z):
        return np.insert(z, 5, 0.)
    # compare() takes the same parameter vector for the independent
    # shape and the native graph. Adapt the unused blend slot only.
    class Adapter:
        def __call__(self, t, **kw):
            return p(torch.cat([t[:5], t[6:]]), **kw)

        def export_step(self, t, *args, **kw):
            return p.export_step(np.delete(t, 5), *args, **kw)
    shape = attempt(lambda: compare(kind, expand(Z), None, p=Adapter()))
    grad = attempt(lambda: check_model(p, Z, 128, lambda z: reference(kind, expand(z), False),
                                       lambda t: exact(pair, t)))
    return dict(shape=shape, gradient=grad, ok=shape["ok"] and grad["ok"])


if __name__ == "__main__":
    path = Path(sys.argv[1])
    data = dict(environment=environment(), parameters=PARAMS, x=Z, axis=AXIS, segments=128,
                limits=LIMIT, scale=SCALE, metrics=["volume","area","cx","cy","cz"], cases=[])
    for pair in (False, True):
        for before in (False, True):
            row = attempt(lambda: run(pair, before))
            row.update(pair=pair, rotate_first=before)
            print(pair, before, row["ok"], row.get("exception", ""), flush=True)
            data["cases"].append(row)
            path.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(row["ok"] for row in data["cases"])))

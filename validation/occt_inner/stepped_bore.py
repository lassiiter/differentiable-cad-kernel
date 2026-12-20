"""Order invariance for a stepped bore, including reciprocal openings and a fillet."""
import json
from math import pi
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from arc_material import boundary
from bore_grad import LIMIT, SCALE, check_model
from models import SCRATCH, environment, serialize
from operations import attempt, mesh_check, step_check

NAMES = ["height", "pilot", "recess", "depth", "cx", "cy"]


def plate(x, bottom, wide_first, model=None):
    h, a, b, d, cx, cy = x
    if model is None:
        body = cq.Solid.makeBox(48., 32., h, (-24., -16., 0.))
    else:
        body = model.sketch().rect(-24., -16., 48., 32.).extrude(h)
    tools = [(a, h+4., -2.), (b, d+3., -3. if bottom else h-d)]
    if model is None:
        # Fixed OCCT construction order, independent of native sequencing.
        for r, height, z in tools:
            body = body.cut(cq.Solid.makeCylinder(r, height, (cx, cy, z)))
        assert body.isValid() and len(body.Shells()) == len(body.Solids()) == 1
    else:
        for r, height, z in (tools[::-1] if wide_first else tools):
            body = body - model.cylinder(r, height).translate(cx, cy, z)
    return body


def formula(x, bottom):
    h, a, b, d, cx, cy = x
    v = 48*32*h
    narrow = pi*a*a*(h-d)
    wide = pi*b*b*d
    remain = v-narrow-wide
    z = (v*h-narrow*(h-d)-wide*(2*h-d))/(2*remain)
    area = 2*(48*32-pi*a*a) + 160*h + 2*pi*(a*(h-d)+b*d)
    q = -(narrow+wide)/remain
    return torch.stack([remain, area, q*cx, q*cy, h-z if bottom else z])


def geometry(p, x, ref, path):
    step = attempt(lambda: step_check(p, x, path, ref))
    mesh = attempt(lambda: mesh_check(p, x, ref))
    shell = dict(ok=False)
    if step.get("valid"):
        actual = cq.importers.importStep(str(path)).val()
        a, b = boundary(actual, ref), boundary(ref, actual)
        shell = dict(to_ref=a, to_native=b, ok=max(a["max_mm"], b["max_mm"]) < 1e-6)
    return dict(step=step, mesh=mesh, boundary=shell, ok=all(v["ok"] for v in (step, mesh, shell)))


def check(x, bottom, wide_first, path):
    def ref(y):
        return plate(tuple(map(float, y)), bottom, False)
    s = ref(x)
    m = solidgrad.Model()
    args = [m.param(k, float(v)) for k, v in zip(NAMES, x)]
    body = plate(args, bottom, wide_first, m)
    p = m.compile(body)
    sharp = geometry(p, x, s, path)
    grad = attempt(lambda: check_model(p, x, 192, ref, lambda t: formula(t, bottom)))
    rounded = cq.Workplane(obj=s).edges().fillet(1.).val()
    assert rounded.isValid() and len(rounded.Shells()) == len(rounded.Solids()) == 1
    fillet = attempt(lambda: geometry(m.compile(body.fillet(1.)), x, rounded, path))
    return dict(reference_mm3=s.Volume(), fillet_mm3=rounded.Volume(), sharp=sharp, fillet=fillet,
                gradient=grad, ok=all(q["ok"] for q in (sharp, grad, fillet)))


if __name__ == "__main__":
    out = Path(sys.argv[1])
    x = np.array([12., 4., 8., 5., -7., 2.])
    data = dict(environment=environment(), parameters=NAMES, x=x, segments=192,
                scale=SCALE, limits=LIMIT, cases=[])
    for bottom in [False, True]:
        for wide_first in [False, True]:
            row = attempt(lambda: check(x, bottom, wide_first, SCRATCH/f"{out.stem}.step"))
            row.update(bottom=bottom, wide_first=wide_first)
            data["cases"].append(row)
            print(bottom, wide_first, [row.get(q, {}).get("ok") for q in ("sharp","gradient","fillet")],
                  row.get("exception", row.get("fillet", {}).get("exception",""))[:150], flush=True)
            out.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(q["ok"] for q in data["cases"])))

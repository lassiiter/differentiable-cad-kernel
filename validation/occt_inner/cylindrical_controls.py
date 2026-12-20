"""Independent shapes, winding, unsupported walls and an open mesh."""
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from cylindrical_moments import corrected, rim_edges
from models import exact, environment, serialize
from operations import attempt


def check(label):
    r, h = 6., 11.
    m = solidgrad.Model()
    x = m.param("h", h)
    s = m.cylinder(r, x)
    ref = None
    if label == "cylinder":
        ref = cq.Solid.makeCylinder(r, h)
    elif label == "block":
        s = m.cube(20., 18., x).translate(-10., -9., 0.)
        ref = cq.Solid.makeBox(20., 18., h, (-10., -9., 0.))
    elif label == "bore":
        s = m.cube(20., 18., x).translate(-10., -9., 0.) - m.cylinder(r, x+2.).translate(0., 0., -1.)
        ref = cq.Solid.makeBox(20., 18., h, (-10., -9., 0.)).cut(
            cq.Solid.makeCylinder(r, h+2., (0., 0., -1.)))
    elif label == "annulus":
        s = s - m.cylinder(4., x+2.).translate(0., 0., -1.)
        ref = cq.Solid.makeCylinder(r, h).cut(cq.Solid.makeCylinder(4., h+2., (0., 0., -1.)))
    elif label == "cone":
        s = m.cone(5., 7., x)
    elif label == "offset":
        s = s.translate(3., -1., 0.)
    elif label == "tilt":
        s = s.rotate(0., 23., 0.)
    elif label != "open":
        raise ValueError(label)
    t = torch.tensor([h], dtype=torch.float64, requires_grad=True)
    v, f, n, nf, _, _ = m.compile(s).forward_with_normals(
        t, circle_segments=64, height_segments=2, mesh_dtype=torch.float64)
    if label == "open":
        f, nf = f[:-1], nf[:-1]
    if ref is None:
        try:
            corrected(v, f, n, nf)
        except ValueError as error:
            expected = "Unpaired" if label == "open" else "Expected horizontal"
            return dict(ok=str(error).startswith(expected), reason=str(error))
        return dict(ok=False, reason="accepted")
    assert ref.isValid() and len(ref.Solids()) == 1
    expected = np.r_[exact(ref), ref.Area()]
    y = corrected(v, f, n, nf)
    values = y.detach().numpy()
    dv = float(torch.autograd.grad(y[0], t)[0][0])
    return dict(value=values, expected=expected, dvolume_dh=dv, exact_derivative=expected[0]/h,
                arcs=len(rim_edges(v, f, n, nf)[0]),
                ok=abs(dv-expected[0]/h) < 1e-7 and max(abs(values-expected)) < 1e-8)


if __name__ == "__main__":
    out = Path(sys.argv[1])
    data = dict(environment=environment(), cases={})
    for label in ("block", "cylinder", "annulus", "bore", "offset", "tilt", "cone", "open"):
        r = attempt(lambda: check(label))
        data["cases"][label] = r
        print(label, r["ok"], r if not r["ok"] else r.get("reason", r.get("arcs")), flush=True)
    out.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))

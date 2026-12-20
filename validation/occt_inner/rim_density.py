"""Check angular refinement on rounded plates, with and without a drilled neighbour."""
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from models import SCRATCH, environment, exact, moments, serialize
from operations import attempt, mesh_check, step_check
from fixtures import boundary
from trim_fields import check_model

PARAM = ["corner", "height"]
X = [8., 12.]
KINDS = ["plain", "drilled", "tilted", "remote"]


def native(kind):
    m = solidgrad.Model()
    r, h = [m.param(k, v) for k, v in zip(PARAM, X)]
    body = m.sketch().rounded_rect(-40., -32., 80., 64., r).extrude(h)
    if kind != "plain":
        bore = m.cylinder(22., h+2.).translate(0., 0., -1.)
        if kind == "remote":
            block = m.cube(60., 60., h).translate(-30., -30., 0.)
            body = body | (block-bore).translate(110., 0., 0.)
        else:
            body = body-bore
    if kind == "tilted":
        body = body.rotate(0., 37., 0.).translate(12., 5., -3.)
    return m.compile(body)


def reference(kind):
    r, h = X
    b = (cq.Workplane("XY").box(80., 64., h, centered=(True, True, False))
         .edges("|Z").fillet(r).val())
    if kind != "plain":
        tool = cq.Solid.makeCylinder(22., h+2., (0., 0., -1.))
        if kind == "remote":
            block = cq.Solid.makeBox(60., 60., h, (-30., -30., 0.))
            b = b.fuse(block.cut(tool).translate((110., 0., 0.)))
        else:
            b = b.cut(tool)
    if kind == "tilted":
        b = b.rotate((0., 0., 0.), (0., 1., 0.), 37.).translate((12., 5., -3.))
    assert b.isValid() and len(b.Solids()) == 1+int(kind == "remote")
    return b


def check(kind, path):
    m, ref = native(kind), reference(kind)
    mesh = mesh_check(m, X, ref)
    step = step_check(m, X, path, ref)
    loaded = cq.Compound.makeCompound(cq.importers.importStep(str(path)).vals())
    limits = [boundary(a, b)["max_mm"] for a, b in [(ref, loaded), (loaded, ref)]]
    counts = []
    for n in (20, 64, 128, 384):
        v, f, _ = m(torch.tensor(X, dtype=torch.float64), circle_segments=n,
                    height_segments=2, mesh_dtype=torch.float64)
        p = v.numpy()
        if kind == "tilted":
            a = np.deg2rad(37.)
            c, s = np.cos(a), np.sin(a)
            p = (p-[12., 5., -3.]) @ np.array([[c, 0., s], [0., 1., 0.], [-s, 0., c]])
        corner = (p[:, 0] >= 32.-1e-9) & (p[:, 0] < 50.) & (p[:, 1] >= 24.-1e-9) & (abs(p[:, 2]) < 1e-9)
        q = p[corner, :2]-[32., 24.]
        assert len(q) >= 3 and max(abs(np.linalg.norm(q, axis=1)-8.)) < 1e-8
        counts.append(dict(segments=n, corner_spans=len(q)-1, vertices=len(v),
                           error=moments(v, f).numpy()-exact(ref)))
    field = check_model(dict(kind=kind, x=X), 128, "roundoff", m, PARAM)
    return dict(mesh=mesh, step=step, boundary_mm=limits, counts=counts, field=field,
                ok=mesh["ok"] and step["ok"] and max(limits) < 1e-6 and field["ok"])


if __name__ == "__main__":
    out = Path(sys.argv[1])
    data = dict(environment=environment(), cases={})
    for kind in KINDS:
        row = attempt(lambda: check(kind, SCRATCH/f"{out.stem}_{kind}.step"))
        print(kind, row["ok"], row.get("exception"), [q["corner_spans"] for q in row.get("counts", [])],
              row.get("mesh", {}).get("error"))
        data["cases"][kind] = row
        out.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))

"""Test native CAD volume derivatives on the six placements with changing imported meshes."""
import json
import math
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from far_axes import OUT, environment


def make(kind, angle, axis, tx):
    m = solidgrad.Model()
    r, h = m.param("radius", 3.), m.param("height", 8.)
    if kind == "bore":
        stock = m.cube(16, 14, h).translate(-8, -7, 0)
        part = stock.difference(m.cylinder(r, h+2).translate(0, 0, -1))
    else:
        part = m.cylinder(r, h)
        if kind == "shell":
            part = part.difference(m.cylinder(1.5, h+2).translate(0, 0, -1))
    return m.compile(part.rotate(*((angle, 0, 0) if axis == "x" else (0, angle, 0))).translate(*tx))


def reference(kind, x):
    r, h = x
    stock = cq.Solid.makeCylinder(r, h)
    if kind == "shell":
        stock = stock.cut(cq.Solid.makeCylinder(1.5, h+2, (0, 0, -1)))
    if kind == "bore":
        stock = cq.Solid.makeBox(16, 14, h, (-8, -7, 0)).cut(
            cq.Solid.makeCylinder(r, h+2, (0, 0, -1)))
    assert stock.isValid() and len(stock.Solids()) == 1
    return stock.Volume()


def probe(case, t, n):
    kind = case["kind"]
    model = make(kind, case["angle"], case["axis"], t)
    x = model.initial_theta()
    base = x.detach().numpy()
    steps = [1/128, 1/256]

    def get(y):
        v, f, _ = model.forward(y, circle_segments=n, height_segments=2, mesh_dtype=torch.float64)
        # Fixed placement. Subtract before multiplying coordinates.
        vol = solidgrad.mass_properties(v-v.new_tensor(t), f)["volume"]
        return vol, [len(v), len(f)]

    exact = reference(kind, base)
    expected = np.array([(1 if kind != "bore" else -1)*2*math.pi*base.prod(), exact/base[1]])
    obj = dict(name=case["name"], kind=kind, axis=case["axis"], angle=case["angle"],
               translation=t, segments=n, occt=exact, analytic=expected.tolist())
    try:
        vol, count = get(x)
        obj.update(volume=vol.item(), mesh=count, rel_error=vol.item()/exact-1)
        grad = torch.autograd.grad(vol, x)[0].numpy()
        obj.update(grad=grad.tolist(), analytic_rel=(grad/expected-1).tolist(), fd=[])
        for h in steps:
            before, after, occt_fd, fresh = [], [], [], []
            for e in h*np.eye(2):
                u, a = get(torch.from_numpy(base-e))
                v, b = get(torch.from_numpy(base+e))
                before.append(a)
                after.append(b)
                occt_fd.append((reference(kind, base+e)-reference(kind, base-e))/(2*h))
                fresh.append((v-u).item()/(2*h))
            obj["fd"].append(dict(h=h, before=before, after=after,
                                  occt=occt_fd, fresh=fresh, rel=((grad-fresh)/expected).tolist()))
    except Exception as err:
        obj["exception"] = repr(err)
    return obj


def main(version):
    inputs = json.loads((OUT/"tilt_direct196.json").read_text())["rows"]
    diffs = json.loads((OUT/"tilt_rims197.json").read_text())["differences"]
    names = {r["name"] for r in diffs if any(r["change"])}
    assert len(names) == 6
    rows = []
    for r in inputs:
        if r["name"] in names:
            for t in [[0., 0., 0.], r["tx"]]:
                for n in (96, 192, 384):
                    row = probe(r, t, n)
                    rows.append(row)
                    if "exception" in row:
                        print(r["name"], n, row["exception"][:130], flush=True)
            print(r["name"], len(rows), flush=True)
    (OUT/f"tilt_gradient{version}.json").write_text(json.dumps(
        dict(environment=environment(), rows=rows), indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main(int(sys.argv[1]))

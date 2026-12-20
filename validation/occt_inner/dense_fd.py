"""Check dense rims with volume and the integral of squared axial normal."""
import json
import math
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from models import environment, serialize
from operations import attempt, build


def program(kind):
    m = solidgrad.Model()
    r = m.param("r", 6.)
    if kind == "Annulus":
        return m.compile(m.revolve([(r, 0), (10, 0), (10, 15), (r, 15)]))
    return m.compile(build(kind, r, m))


def analytic(kind, r, n):
    # Polygon frustum with aligned regular rings. Split side normals
    # come from the analytic carrier, not the triangular facets.
    angle = math.pi/n
    disk = n*math.cos(angle)*math.sin(angle)
    if kind == "Cylinder":
        return [15*disk*r*r, 2*disk*r*r]
    if kind == "Annulus":
        return [15*disk*(100-r*r), 2*disk*(100-r*r)]
    slant = math.hypot(15, (7-r)*math.cos(angle))
    side = n*math.sin(angle)*(7+r)*slant
    axial_squared = (7-r)**2/(225+(7-r)**2)
    return [5*disk*(49+7*r+r*r), disk*(49+r*r)+side*axial_squared]


def continuum(kind, r):
    if kind == "Annulus":
        ref = cq.Solid.makeCylinder(10., 15.).cut(cq.Solid.makeCylinder(r, 15.))
    else:
        ref = build(kind, r)
    assert ref.isValid()
    # Axial normal component is constant on every surface in this family.
    return [ref.Volume(), sum(f.Area()*f.normalAt().z**2 for f in ref.Faces())]


def stats(v, f, normals, af):
    a, b, c = v[f.long()].unbind(1)
    cross = torch.linalg.cross(b-a, c-a)
    volume = (a*cross).sum()/6
    weighted = (cross.norm(dim=-1)*normals[af.long(), 2].square().mean(dim=1)).sum()/2
    return torch.stack([volume, weighted])


def run(kind, n):
    p = program(kind)
    k = min(n, 512)

    def native(t):
        return p.forward_with_normals(t, circle_segments=n, retain_handle=True,
                                      mesh_dtype=torch.float64)

    t = torch.tensor([6.], dtype=torch.float64, requires_grad=True)
    v, f, norm, af, _, meta = native(t)
    y = stats(v, f, norm, af)
    g = np.array([torch.autograd.grad(q, t, retain_graph=True)[0].item() for q in y])
    handle = meta.handle

    def sample(r):
        fresh = native(torch.tensor([r], dtype=torch.float64))
        raw = [handle.evaluate_frozen_f64_bytes, handle.evaluate_frozen_normals_f64_bytes]
        pos, nor = [torch.from_numpy(np.frombuffer(fn([r]), dtype=np.float64).copy().reshape(-1, 3))
                    for fn in raw]
        return dict(r=r, fresh=stats(*fresh[:4]).numpy(), frozen=stats(pos, f, nor, af).numpy(),
                    polygon=analytic(kind, r, k), occt=continuum(kind, r),
                    same_faces=torch.equal(f, fresh[1]), same_corners=torch.equal(af, fresh[3]))

    delta = abs(y.detach().numpy()-analytic(kind, 6., k))
    row = dict(request=n, effective=k, value=y.detach().numpy(), value_error=delta,
               gradient=g, checks=[], ok=bool(max(delta) < 1e-6))
    for h in [1e-4, 5e-5]:
        minus, plus = sample(6-h), sample(6+h)
        fd = {key: (np.array(plus[key])-minus[key])/(2*h)
              for key in ["fresh", "frozen", "polygon", "occt"]}
        rel = {key: abs(g/x-1) for key, x in fd.items()}
        passed = all(max(err) < (0.002 if key == "occt" else 1e-5) for key, err in rel.items())
        row["checks"].append(dict(h=h, minus=minus, plus=plus, fd=fd, relative=rel, ok=passed))
        row["ok"] &= passed
    return row


if __name__ == "__main__":
    data = dict(environment=environment(), metrics=["volume", "integral_normal_z_squared"], cases={})
    for kind in ["Cylinder", "Cone", "Annulus"]:
        cases = data["cases"][kind] = []
        for n in [384, 513, 768]:
            row = attempt(lambda: run(kind, n))
            cases.append(row)
            print(kind, n, row["ok"], row.get("exception", row.get("value_error")), flush=True)
            Path(sys.argv[1]).write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for rows in data["cases"].values() for r in rows)))

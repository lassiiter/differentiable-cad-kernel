"""Axial cutters crossing the two circular boundaries of a partial turn."""
import json
from pathlib import Path
import sys

import cadquery as cq
import numpy as np
import torch
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from arc_material import boundary
from bore_grad import LIMIT, SCALE, check_model
from models import SCRATCH, environment, exact, serialize
from operations import attempt, mesh_check, physical, step_check
from sector_bores import NAMES, build, profile
from tolerances import inspect

ANGLES = (90., 180., 227.5, 320.)


def reference(kind, z):
    a, b, h, angle, r, x, y = map(float, z)
    stock = cq.Workplane("XZ").polyline(profile(kind, a, b, h)).close().revolve(
        angle, (0., 0.), (0., 1.)).val()
    tool = cq.Solid.makeCylinder(r, 18., (x, y, 5. if kind == "blind" else -1.))
    part = stock.cut(tool)
    assert part.isValid() and len(part.Solids()) == len(part.Shells()) == (1 if kind == "blind" else 2)
    return part


def formula(kind, z):
    a, b, h, degrees, r, x, y = z
    angle, d = torch.deg2rad(degrees), torch.hypot(x, y)
    # The complete cutter disk stays between meridians. Each circle
    # intersects it in a lens. Subtract the inner lens from the outer.
    bearing, spread = torch.atan2(y, x), torch.asin(r/d)
    assert spread < bearing < angle-spread and a-r < d < b+r

    def lens(radius):
        alpha = torch.acos((radius**2+d**2-r**2)/(2*radius*d))
        beta = torch.acos((r**2+d**2-radius**2)/(2*r*d))
        cap = r**2*(beta-beta.sin()*beta.cos())
        area = cap+radius**2*(alpha-alpha.sin()*alpha.cos())
        return area, cap, 2*r*beta, 2*radius*alpha

    outer, inner = lens(a), lens(b)
    lost, translated, new_arc = [u-v for u, v in zip(outer[:3], inner[:3])]
    old_arc = outer[3]+inner[3]
    area = (a*a-b*b)*angle/2
    length = (a+b)*angle+2*(a-b)
    moment = (a**3-b**3)/3
    floor = 5. if kind == "blind" else 0.
    depth = h-floor
    volume = area*h-lost*depth
    surface = 2*area+h*length+depth*(new_arc-old_arc)
    if kind != "blind":
        surface = surface-2*lost
    mx = moment*angle.sin()*h-translated*x*depth
    my = moment*(1-angle.cos())*h-translated*y*depth
    mz = (area*h**2-lost*(h**2-floor**2))/2
    return torch.stack([volume, surface, mx/volume, my/volume, mz/volume])


def components(model, z, ref, n):
    v, f, _ = model(torch.tensor(z), circle_segments=n, height_segments=2,
                    mesh_dtype=torch.float64)
    f = f.numpy().astype(np.int64)
    links = coo_matrix((np.ones(f.size), (f.ravel(), np.roll(f, -1, axis=1).ravel())),
                       shape=(len(v), len(v)))
    count, group = connected_components(links, directed=False)
    euler = [int((group == k).sum()-(group[f[:, 0]] == k).sum()//2) for k in range(count)]
    return dict(count=count, euler=euler, ok=count == len(ref.Solids()) and all(q == 2 for q in euler))


def pieces(path, ref):
    imported = cq.Compound.makeCompound(cq.importers.importStep(str(path)).vals())
    def ordered(s):
        return sorted(s.Solids(), key=lambda q: q.Volume())
    actual, target = ordered(imported), ordered(ref)
    checks = []
    for a, b in zip(actual, target):
        assert len(a.Shells()) == len(b.Shells()) == 1
        props = physical(exact(a), a.Area(), exact(b), b.Area(), "step")
        uv, vu = boundary(a, b), boundary(b, a)
        checks.append(dict(expected=b.Volume(), properties=props, forward=uv, reverse=vu,
                           ok=a.isValid() and props["ok"] and max(uv["max_mm"], vu["max_mm"]) < 1e-6))
    tol = inspect(imported)
    return dict(solids=len(actual), shells=len(imported.Shells()), checks=checks, tolerance=tol,
                ok=len(actual) == len(target) and all(q["ok"] for q in checks) and tol["max_mm"] < 1e-5)


def test(kind, z, reverse, path, quick):
    ref = reference(kind, z)
    obs = np.array([ref.Volume(), ref.Area(), *ref.Center().toTuple()])
    analytic = formula(kind, torch.tensor(z)).numpy()
    assert np.allclose(obs, analytic, atol=1e-10, rtol=1e-11), (obs, analytic)
    model = build(kind, z, reverse)
    step = attempt(lambda: step_check(model, z, path, ref))
    mesh = attempt(lambda: mesh_check(model, z, ref))
    topology = attempt(lambda: components(model, z, ref, 128))
    checks = attempt(lambda: pieces(path, ref)) if step.get("valid") else dict(ok=False)
    sub = dict(step=step, mesh=mesh, topology=topology, pieces=checks)
    if not quick:
        sub["gradient"] = attempt(lambda: check_model(model, z, 192, lambda t: reference(kind, t),
                                                      lambda t: formula(kind, t)))
    return dict(occt=obs, analytic=analytic, expected_solids=len(ref.Solids()),
                **sub, ok=all(r["ok"] for r in sub.values()))


if __name__ == "__main__":
    out = Path(sys.argv[1])
    quick = "--quick" in sys.argv
    data = dict(environment=environment(), parameters=NAMES, quick=quick, scale=SCALE,
                limits=LIMIT, cases={})
    for angle in ANGLES:
        for kind in ("tube", "blind"):
            z = np.array([12., 7., 14., angle, 3.1, 7.2, 6.1])
            reverse = angle > 180.
            key = f"{kind}_{angle:g}"
            row = attempt(lambda: test(kind, z, reverse, SCRATCH/f"{out.stem}_{key}.step", quick))
            row.update(kind=kind, x=z, reverse=reverse)
            data["cases"][key] = row
            print(key, row.get("exception", ""), row.get("step", {}).get("solids"),
                  {k:v.get("exception", v["ok"]) for k,v in row.items() if isinstance(v, dict)})
            out.write_text(json.dumps(data, default=serialize, indent=2, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))

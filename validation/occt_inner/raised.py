"""Hollow boss arrays on one or two circular shoulders. Lengths in mm."""
import json
from math import pi
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from arc_material import boundary
from bore_grad import check_model, LIMIT, SCALE
from models import SCRATCH, environment, serialize
from operations import LIMITS, attempt, mesh_check, step_check
from tolerances import inspect
import trim_fields

ROOT = Path(__file__).resolve().parents[2]/"docs/results/occt_inner/fixtures"
INPUT = json.loads((ROOT/"raised_native110.json").read_text())["cases"]


def parameters(d):
    return (d["width"], d["depth"], d["height"]-d["rise"], d["inset"], d["drop"],
            d["pitch"], d["boss_radius"], d["bore_radius"], d["rise"])


def program(seed):
    m = solidgrad.Model()
    d = {k: m.param(k, float(v), bounds=(.5*v, 1.55*v)) for k, v in seed.items()}
    w, depth, h, u, drop, pitch, a, b, rise = parameters(d)
    r = (u*u+drop*drop)/(2*u)
    x = w/2
    z = h-drop
    s = m.sketch(origin=(0, depth/2, 0), y_dir=(0, 0, 1)).move_to(-x, 0)
    if "gap_width" in d:
        g, l = d["gap_width"]/2, d["gap_height"]
        s = (s.line_to(-g, 0).line_to(-g, l).line_to(g, l).line_to(g, 0)
             .line_to(x, 0).line_to(x, z).arc_to(x-u, h, center=(x-r, z), ccw=True))
        cols = [i*pitch/2 for i in (-3, -1, 1, 3)]
    else:
        s = s.line_to(x, 0).line_to(x, h)
        cols = [i*pitch/2+u/2 for i in (-1, 1)]
    part = (s.line_to(-x+u, h).arc_to(-x, z, center=(-x+r, z), ccw=True)
            .close().extrude(depth))
    pts = [(i, j*pitch/2) for i in cols for j in (-1, 1)]
    for cx, cy in pts:
        part = part | m.cylinder(a, rise+1).translate(cx, cy, h-1)
    for cx, cy in pts:
        part = part - m.cylinder(b, rise+1).translate(cx, cy, h)
    return m.compile(part)


def reference(d):
    w, depth, h, u, drop, pitch, a, b, rise = parameters(d)
    r = (u*u+drop*drop)/(2*u)
    x, y, z = w/2, depth/2, h-drop
    bridge = "gap_width" in d
    assert 0 < u < drop < h and 0 < b < a < pitch/2 and pitch/2+a < y
    assert (1.5 if bridge else .5)*pitch+a < x-(u if bridge else u/2)
    # Cut the two outer wings with transverse cylindrical tools. This
    # construction uses neither sketch arcs nor a sampled polyline.
    box = cq.Solid.makeBox
    cyl = cq.Solid.makeCylinder
    blank = box(w, depth, h, (-x, -y, 0))
    wing = box(u, depth+2, drop+1, (-x, -y-1, z))
    tool = wing.cut(cyl(r, depth+4, (r-x, -y-2, z), (0, 1, 0)))
    cuts = [tool]
    if bridge:
        g, l = d["gap_width"], d["gap_height"]
        assert g/2 < x-u and 0 < l < h
        cuts.extend([tool.mirror("YZ"), box(g, depth+2, l+1, (-g/2, -y-1, -1))])
    stock = blank.cut(*cuts)
    # Add annuli directly with a floor coincident with the top face.
    bosses = []
    n = 4 if bridge else 2
    for i in range(n):
        cx = (i-(n-1)/2)*pitch + (0 if bridge else u/2)
        for cy in (-pitch/2, pitch/2):
            bosses.append(cyl(a, rise, (cx, cy, h)).cut(cyl(b, rise+2, (cx, cy, h-1))))
    result = stock.fuse(*bosses).clean()
    assert result.isValid() and len(result.Solids()) == len(result.Shells()) == 1
    return result


def formula(d):
    w, depth, h, u, drop, pitch, a, b, rise = parameters(d)
    n = 2 if "gap_width" in d else 1
    gap, opening = d.get("gap_width", 0), d.get("gap_height", 0)
    r = (u*u+drop*drop)/(2*u)
    angle = torch.asin(drop/r)
    integral = (drop*(r-u)+r*r*angle)/2
    lost = r*drop-integral
    mz_lost = (h-drop)*lost + r*drop**2/2 - (r**3-(r-u)**3)/3
    area = w*h-n*lost-gap*opening
    length = 2*(w+h+opening)+n*(r*angle-u-drop)
    mx = (2-n)*(w*lost/2-r*lost+drop**3/6)
    mz = w*h*h/2-n*mz_lost-gap*opening**2/2
    added = 4*n*pi*(a*a-b*b)*rise
    volume = area*depth+added
    surface = 2*area+length*depth+8*n*pi*(a+b)*rise
    return torch.stack([volume, surface, (mx*depth+(2-n)*u*added/2)/volume,
                        0*pitch, (mz*depth+(h+rise/2)*added)/volume])


def compare(path, ref):
    actual = cq.Compound.makeCompound(cq.importers.importStep(str(path)).vals())
    missing, extra = ref.cut(actual), actual.cut(ref)
    common = ref.intersect(actual)
    tol = inspect(actual)
    ab, ba = boundary(ref, actual), boundary(actual, ref)
    empty = [c.isValid() and not c.Solids() and not c.Faces() for c in (missing, extra)]
    delta = abs(common.Volume()-ref.Volume())
    return dict(empty=empty, common_error_mm3=delta, tolerance=tol, forward=ab, reverse=ba,
                ok=all(empty) and common.isValid() and len(common.Solids()) == 1
                and delta < 1e-6 and tol["max_mm"] < 1e-5 and max(ab["max_mm"], ba["max_mm"]) < 1e-6)


def test(key, seed, mode, stem):
    x = np.array(list(seed.values()))
    model = program(seed)
    wrap = lambda t: dict(zip(seed, t, strict=True))
    if mode == "fields":
        return trim_fields.check_model(dict(kind=key, x=x), 96, "roundoff", model, list(seed))
    if mode == "grad":
        return check_model(model, x, 192, lambda t: reference(wrap(t)), lambda t: formula(wrap(t)))
    ref = reference(seed)
    obs = np.array([ref.Volume(), ref.Area(), *ref.Center().toTuple()])
    calc = formula(wrap(torch.tensor(x))).numpy()
    assert np.allclose(obs, calc, atol=1e-10, rtol=1e-11), (obs, calc)
    path = SCRATCH/f"{stem}_{key}.step"
    step = attempt(lambda: step_check(model, x, path, ref))
    mesh = attempt(lambda: mesh_check(model, x, ref))
    overlap = attempt(lambda: compare(path, ref)) if step.get("valid") else dict(ok=False)
    return dict(step=step, mesh=mesh, overlap=overlap, analytic=calc, occt=obs,
                ok=all(r["ok"] for r in (step, mesh, overlap)))


if __name__ == "__main__":
    out, mode = Path(sys.argv[1]), sys.argv[2]
    assert mode in ("solid", "grad", "fields")
    data = dict(environment=environment(), mode=mode, limits=LIMITS, gradient_limits=LIMIT,
                scale=SCALE, field_limit=trim_fields.LIMIT, seed=trim_fields.SEED, cases={})
    for key in sys.argv[3:] or INPUT:
        seed = INPUT[key]["dimensions_mm"]
        row = attempt(lambda: test(key, seed, mode, out.stem))
        row["parameters"] = seed
        data["cases"][key] = row
        print(key, row["ok"], row.get("exception", "")[:180],
              [row[k].get("ok") for k in ("step", "mesh", "overlap") if isinstance(row.get(k), dict)],
              [p.get("parameter", p.get("i")) for p in row.get("probes", []) if not p["ok"]])
        out.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))

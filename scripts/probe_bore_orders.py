"""Two separated bores, one treated rim, all three feature orders."""

import argparse
from itertools import product
import json
import math
from pathlib import Path
import random
import tempfile

import cadquery as cq
import torch

import solidgrad as dc
from check_bore_geometry import geometry, passed
from probe_bore_rims import reference, header, measure, valid, volume
from probe_bore_finish import probe

ORDERS = ("ABF", "BAF", "AFB")
NAMES = ("target", "other", "finish")
DENSITIES = (24, 48, 128, 256)
EDITS = [(1., 1., 1.)] + [tuple(scale if j == k else 1. for j in range(3))
                          for k in range(3) for scale in (.98, 1.02)]


def cases(reserved):
    rng = random.Random(836927)
    for rounded, treatment in product((False, True), ("chamfer", "fillet")):
        if reserved:
            a = [rng.uniform(4., 6.), rng.uniform(5., 10.)]
            b = [rng.uniform(13., 15.), rng.uniform(5., 10.)]
            r, other = rng.uniform(1.1, 1.9), rng.uniform(1.9, 2.4)
            c, angle = rng.uniform(.25, .85), rng.uniform(10., 40.)
            if treatment == "chamfer":
                a, b, r, other = b, a, other, r
        else:
            a, b = [8., 7.], [15., 7.]
            r, other, c, angle = 2., 1.5, .5, 0.
        for order in ORDERS:
            yield dict(order=order, rounded=rounded, treatment=treatment, center=a, second=b,
                       radius=r, other=other, size=c, angle=angle, cap=0. if reserved else 10.)


def model(spec):
    m = dc.Model()
    stock = m.cube(20., 15., 10.)
    if spec["rounded"]:
        stock = stock.fillet_edges(1.5, direction=(0., 0., 1.))

    def drill(radius, center):
        tool = m.cylinder(radius, 12.)
        if spec["angle"]:
            return tool.rotate(180., 0., 0.).translate(*center, 11.)
        return tool.translate(*center, -1.)

    a = drill(m.param(NAMES[0], spec["radius"]), spec["center"])
    b = drill(m.param(NAMES[1], spec["other"]), spec["second"])
    size = m.param(NAMES[2], spec["size"])
    for op in spec["order"]:
        if op == "F":
            x, y = spec["center"]
            finish = stock.fillet_edges if spec["treatment"] == "fillet" else stock.chamfer_edges
            stock = finish(size, near=(x+spec["radius"], y, spec["cap"]))
        else:
            stock = stock - (a if op == "A" else b)
    if spec["angle"]:
        stock = stock.rotate(spec["angle"], 0., 0.).translate(-3., 2., 5.)
    p = m.compile(stock)
    if tuple(p.param_names) != NAMES:
        raise ValueError(p.param_names)
    return p


def expected(spec):
    shape, target, slope = reference(spec)
    r, other, c = spec["radius"], spec["other"], spec["size"]
    shape = shape.cut(cq.Solid.makeCylinder(other, 12., (*spec["second"], -1.)))
    target -= math.pi*other**2*10.
    alpha = 1. if spec["treatment"] == "chamfer" else 2. - math.pi/2.
    return shape, target, [-math.pi*(20*r+alpha*c*c), -20*math.pi*other, slope]


def profile(shape, spec, target, world=False):
    if world and spec["angle"]:
        shape = shape.translate((3., -2., -5.)).rotate((0., 0., 0.), (1., 0., 0.), -spec["angle"])
    data = geometry(shape, target, spec)
    other = spec["other"]
    wall, = [f for f in shape.Faces() if f.geomType() == "CYLINDER"
             and math.dist(f._geomAdaptor().Location().Coord()[:2], spec["second"]) < 1e-7]
    g = wall._geomAdaptor()
    errors = [data["profile_error"], abs(g.Radius()-other), abs(abs(g.Axis().Direction().Z())-1.)]
    for height in (0., spec.get("height", 10.)):
        arcs = [e for e in wall.Edges() if e.geomType() == "CIRCLE"
                and abs(e.radius()-other) < 1e-7 and abs(e.startPoint().z-height) < 1e-7
                and abs(e.endPoint().z-height) < 1e-7]
        errors.append(abs(sum(e.Length() for e in arcs)-math.tau*other))
    data["profile_error"] = max(errors)
    return data


def edit(p, spec, factors, path):
    t = p.initial_theta(dtype=torch.float64)
    q = (t.detach()*t.new_tensor(factors)).requires_grad_()
    r, s, c = q.tolist()
    dims = dict(spec, radius=r, other=s, size=c)
    shape, target, slopes = expected(dims)
    v, f, n, a, _, meta = p.forward_with_normals(q, circle_segments=48, mesh_dtype=q.dtype,
                                                retain_handle=True)
    grad, = torch.autograd.grad(volume(v, f), q)
    result = dict(factors=factors, params=q.tolist(), expected=slopes, rates=grad.tolist(),
                  reference=profile(shape, dims, target), target=target,
                  seeding=meta.handle.analytical_seeding_stats(), mesh=measure(v.detach(), f, n.detach(), a))
    for mode in ("direct", "retained"):
        if mode == "direct":
            p.export_step(q, path)
        else:
            path.write_bytes(meta.handle.export_step_bytes())
        result[mode] = profile(cq.importers.importStep(str(path)).val(), dims, target, True)
    result["ok"] = passed(result)
    return result


def run(row, path, mode):
    spec = row["spec"]
    p = model(spec)
    t = p.initial_theta(dtype=torch.float64)
    if mode == "motion":
        _, target, slopes = expected(spec)
        probe(row, p, t, target, slopes, NAMES, (2./3., -1./3., 2./3.))
    elif mode == "geometry":
        results = row["edits"] = []
        for factors in EDITS:
            try:
                results.append(edit(p, spec, factors, path))
            except Exception as exc:
                results.append(dict(ok=False, factors=factors, error=repr(exc)[:400]))
        row["ok"] = all(e["ok"] for e in results)
    else:
        results = row["samples"] = []
        for segments in DENSITIES:
            v, f, n, a, _, _ = p.forward_with_normals(t, circle_segments=segments,
                                                       mesh_dtype=t.dtype, retain_handle=True)
            results.append(dict(segments=segments, mesh=measure(v.detach(), f, n.detach(), a)))
        row["ok"] = all(valid(e["mesh"]) for e in results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("mode", choices=("geometry", "motion", "density"))
    parser.add_argument("--reserved", action="store_true")
    args = parser.parse_args()
    data = dict(**header(), cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for i, spec in enumerate(cases(args.reserved)):
            row = dict(spec=spec, ok=False)
            try:
                run(row, Path(tmp)/"test.step", args.mode)
            except Exception as exc:
                row["error"] = repr(exc)[:400]
            print(i, row["ok"], row.get("error", ""), flush=True)
            data["rows"].append(row)
            args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")

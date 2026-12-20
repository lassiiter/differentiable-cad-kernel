"""Continuous recovery and independent first-variation checks on drilled plates."""

import argparse
from itertools import product
import json
import math
from pathlib import Path
import random
import tempfile
from time import perf_counter

import cadquery as cq
import torch

import solidgrad as dc
from probe_bore_fit import START
from probe_bore_orders import cases, ORDERS, profile
from probe_bore_rims import describe, header
from validate_bore_arrays import analytical

DT = torch.float64
KEYS = ("radius", "other", "size", "angle", "tx", "ty", "tz")


def specs(reserved):
    if not reserved:
        for s in cases(False):
            if s["order"] == "ABF":
                yield dict(s, width=20., depth=15., height=10., corner=1.5, tx=0., ty=0., tz=0.,
                           start=list(START))
        return
    draw = random.Random(841073).uniform
    for rounded, treatment, order in product((False, True), ("chamfer", "fillet"), ORDERS):
        w, d, h, corner = draw(20, 30), draw(14, 20), draw(6, 13), draw(1, 2)
        yield dict(rounded=rounded, treatment=treatment, order=order, width=w, depth=d, height=h,
                   corner=corner, cap=h, center=[draw(5, 7), draw(5, 9)], second=[w-draw(4, 6), draw(5, 9)],
                   radius=draw(1.4, 2.2), other=draw(1.1, 1.9), size=draw(.35, .85),
                   start=[draw(1.35, 2.25), draw(1.05, 1.95), draw(.3, .9)],
                   angle=draw(10, 55), tx=draw(-10, 10), ty=draw(-10, 10), tz=draw(-10, 10))


def program(s, pose=False):
    m = dc.Model()
    h = s["height"]
    stock = m.cube(s["width"], s["depth"], h)
    if s["rounded"]:
        stock = stock.fillet_edges(s["corner"], direction=(0., 0., 1.))
    a, b, c = [m.param(k, v) for k, v in zip(KEYS[:3], s["start"], strict=True)]
    for op in s["order"]:
        if op == "F":
            x, y = s["center"]
            finish = stock.fillet_edges if s["treatment"] == "fillet" else stock.chamfer_edges
            stock = finish(c, near=(x+s["start"][0], y, h))
        else:
            r, xy = (a, s["center"]) if op == "A" else (b, s["second"])
            stock = stock - m.cylinder(r, h+2.).translate(*xy, -1.)
    if pose or s["angle"]:
        angle, *offset = [m.param(k, s[k]) if pose else s[k] for k in KEYS[3:]]
        stock = stock.rotate(angle, 0., 0.).translate(*offset)
    p = m.compile(stock)
    if tuple(p.param_names) != (KEYS if pose else KEYS[:3]):
        raise ValueError(p.param_names)
    return p


def reference(s):
    h, r, c = s["height"], s["radius"], s["size"]
    stock = cq.Workplane("XY").box(s["width"], s["depth"], h, centered=False)
    if s["rounded"]:
        stock = stock.edges("|Z").fillet(s["corner"])
    solid = stock.val().cut(cq.Solid.makeCylinder(r, h+2., (*s["center"], -1.)))
    rim, = [e for e in solid.Edges() if e.geomType() == "CIRCLE"
            and abs(e.Length()-math.tau*r) < 1e-8 and abs(e.Center().z-h) < 1e-8]
    solid = solid.chamfer(c, None, [rim]) if s["treatment"] == "chamfer" else solid.fillet(c, [rim])
    solid = solid.cut(cq.Solid.makeCylinder(s["other"], h+2., (*s["second"], -1.)))
    solid = solid.rotate((0., 0., 0.), (1., 0., 0.), s["angle"]).translate(tuple(s[k] for k in KEYS[4:]))
    props = describe(solid, 1.)
    del props["error"]
    if not props["valid"] or props["solids"] != 1:
        raise ValueError(props)
    return props


def local(s, moments):
    v, x, y, z = moments
    angle = math.radians(s["angle"])
    u = x-v*(s["tx"]+s["center"][0])
    w = math.cos(angle)*(z-v*s["tz"])-math.sin(angle)*(y-v*s["ty"])-v*s["height"]/2
    return torch.stack((v, u, w))


def raw(props):
    return props["volume"]*torch.tensor([1., *props["centroid"]], dtype=DT)


def solve(p, s, target, n, steps):
    q = p.initial_theta(dtype=DT).detach()
    for _ in range(10):
        t = q.detach().requires_grad_()
        handle = p.capture(t, circle_segments=n)
        error = local(s, p.plate_moments(t, circle_segments=n, pre_captured=handle))-target
        j = torch.stack([torch.autograd.grad(r, t, retain_graph=i < 2)[0]
                         for i, r in enumerate(error.unbind())])
        steps.append(dict(x=t.tolist(), residual=error.tolist(), condition=float(torch.linalg.cond(j))))
        if float(error.detach().abs().max()) < 1e-8:
            return q
        delta = torch.linalg.solve(j, error.detach())
        q = q - delta/max(1., float(delta.abs().max())/.2)
    raise ValueError("did not converge")


def verify(p, s, q, path, n):
    p.export_step(q, path)
    shape = cq.importers.importStep(str(path)).val()
    actual = dict(s, **dict(zip(KEYS[:3], q.tolist(), strict=True)))
    intended = reference(s)
    rebuilt = reference(actual)
    step = describe(shape, intended["volume"])
    local_part = shape.translate(tuple(-s[k] for k in KEYS[4:])).rotate(
        (0., 0., 0.), (1., 0., 0.), -s["angle"])
    trims = profile(local_part, actual, rebuilt["volume"])
    m = p.plate_moments(q, circle_segments=n)
    return dict(step=step, intended=intended, rebuilt=rebuilt, profile=trims["profile_error"],
                native=dict(volume=m[0].item(), centroid=(m[1:]/m[0]).tolist()))


def recover(row, path):
    s, n = row["spec"], row["segments"]
    target = local(s, raw(reference(s)))
    p = program(s)
    row.update(target=target.tolist(), steps=[])
    start = perf_counter()
    q = solve(p, s, target, n, row["steps"])
    row["seconds"] = perf_counter()-start
    row["relative"] = (q/q.new_tensor([s[k] for k in KEYS[:3]])-1.).abs().tolist()
    row["fit"] = verify(p, s, q, path, n)
    row["edit"] = verify(p, dict(s, size=s["size"]+.05), q+q.new_tensor([0., 0., .05]), path, n)


def directions():
    yield from zip(KEYS, torch.eye(len(KEYS), dtype=DT), strict=True)
    yield "mixed", torch.tensor([.3, -.4, .5, .8, .7, -.2, .4], dtype=DT)


def gradient(row):
    s = row["spec"]
    p = program(s, pose=True)
    x = torch.tensor([s[k] for k in KEYS], dtype=DT, requires_grad=True)
    h = p.capture(x, circle_segments=48)
    m = p.plate_moments(x, circle_segments=48, pre_captured=h)
    row.update(seeds=h.analytical_seeding_stats(), native=m.tolist(), reference=reference(s), probes=[])
    # Normalize mm^3 and world mm^4 to similar scales before contraction.
    weights = x.new_tensor([1., .04, -.03, .05])/1000.
    grad, = torch.autograd.grad(m@weights, x)
    for name, direction in directions():
        for step in (1e-5, 5e-6):
            record = dict(name=name, step=step, slope=float(grad@direction), ends=[])
            row["probes"].append(record)
            for sign in (1, -1):
                t = x.detach() + sign*step*direction
                fresh = p.capture(t, circle_segments=48, expected_signature=h.signature)
                values = p.plate_moments(t, circle_segments=48, pre_captured=fresh)
                ref = reference(dict(s, **dict(zip(KEYS, t.tolist(), strict=True))))
                record["ends"].append(dict(native=values.tolist(), reference=ref))


def passed(row):
    if "error" in row:
        return False
    if "steps" in row:
        if max(row["relative"]) >= 1e-4 or max(map(abs, row["steps"][-1]["residual"])) >= 1e-8:
            return False
        for label in ("fit", "edit"):
            e = row[label]
            ref, out = e["intended"], e["step"]
            if not (out["valid"] and out["solids"] == 1 and out["kinds"] == ref["kinds"]
                    and e["profile"] < 1e-7 and abs(out["volume"]/ref["volume"]-1) < 1e-6
                    and math.dist(out["centroid"], ref["centroid"]) < 1e-5):
                return False
            for other in (out, e["rebuilt"]):
                if not (abs(e["native"]["volume"]/other["volume"]-1) < 1e-8
                        and math.dist(e["native"]["centroid"], other["centroid"]) < 1e-7):
                    return False
        return True
    expected = list(product([k for k, _ in directions()], (1e-5, 5e-6)))
    if not analytical(row["seeds"]) or expected != [(p["name"], p["step"]) for p in row["probes"]]:
        return False
    return all(max(errors(p)) < 1e-6 for p in row["probes"])


def errors(probe):
    weights = torch.tensor([1., .04, -.03, .05], dtype=DT)/1000.
    for kind in ("native", "reference"):
        a, b = [raw(e[kind]) if kind == "reference" else torch.tensor(e[kind], dtype=DT)
                for e in probe["ends"]]
        slope = float((a-b)@weights)/(2.*probe["step"])
        yield abs(probe["slope"]-slope)/max(1., abs(slope), abs(probe["slope"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--reserved", action="store_true")
    parser.add_argument("--grad", action="store_true")
    args = parser.parse_args()
    data = dict(**header(), cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for s, n in product(specs(args.reserved), (48,) if args.grad else (48, 128)):
            row = dict(spec=s, segments=n)
            data["rows"].append(row)
            try:
                if args.grad:
                    gradient(row)
                else:
                    recover(row, Path(tmp)/"part.step")
                row["ok"] = passed(row)
            except Exception as exc:
                row.update(ok=False, error=repr(exc)[:400])
            print(len(data["rows"]), row["ok"], row.get("relative"), row.get("error", ""), flush=True)
            args.output.write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")
    if not all(r["ok"] for r in data["rows"]):
        raise SystemExit(1)

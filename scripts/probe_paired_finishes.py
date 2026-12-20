"""Exercise two independently finished through bores, checking both treatments."""
import argparse
from itertools import product
import json
import math
from pathlib import Path
import random
import resource
import tempfile
from time import perf_counter

import cadquery as cq
import torch

import solidgrad as dc
from check_bore_geometry import geometry
from probe_bore_rims import describe, header
from validate_bore_arrays import analytical, measure, valid

NAMES = ("ra", "rb", "fa", "fb", "angle", "shift")
KINDS = ("chamfer", "fillet")
EDITS = [[1.]*4]+[[scale if i == j else 1. for i in range(4)]
                   for j in range(4) for scale in (.98, 1.02)]


def cases(reserved=False):
    rng = random.Random(851963)
    for rounded, a, b, cap, order in product((False, True), KINDS, KINDS, (10., 0.),
                                            ("ABFG", "ABGF", "AFBG")):
        if reserved:
            if order != ("ABFG", "ABGF", "AFBG")[int(rounded)+int(a == b)]:
                continue
            centers = [[rng.uniform(4., 7.), rng.uniform(4., 10.)],
                       [rng.uniform(13., 16.), rng.uniform(4., 10.)]]
            values = [rng.uniform(1.1, 1.9) for _ in range(2)] + [
                rng.uniform(.25, .8) for _ in range(2)] + [rng.uniform(10., 55.), rng.uniform(-6., 6.)]
        else:
            centers = [[8., 7.], [15., 7.]]
            values = [2., 1.5, .5, .35, 0., 0.]
        yield dict(rounded=rounded, kinds=[a, b], caps=[10., cap], order=order,
                   centers=centers, values=values)


def model(s, *, moving=False):
    m = dc.Model()
    p = m.cube(20., 15., 10.)
    if s["rounded"]:
        p = p.fillet_edges(1.5, direction=(0., 0., 1.))
    q = [m.param(k, v) for k, v in zip(NAMES, s["values"], strict=True)]
    for op in s["order"]:
        i = int(op in "BG")
        x, y = s["centers"][i]
        if op in "AB":
            p = p - m.cylinder(q[i], 12.).translate(x, y, -1.)
        else:
            finish = p.chamfer_edges if s["kinds"][i] == "chamfer" else p.fillet_edges
            pick = x + (q[i] if moving else s["values"][i])
            p = finish(q[i+2], near=(pick, y, s["caps"][i]))
    prog = m.compile(p.rotate(q[4], 0., 0.).translate(0., q[5], 0.))
    if tuple(prog.param_names) != NAMES:
        raise ValueError(prog.param_names)
    return prog


def reference(s, q):
    p = cq.Workplane("XY").box(20., 15., 10., centered=False)
    if s["rounded"]:
        p = p.edges("|Z").fillet(1.5)
    body = p.val()
    for i, center in enumerate(s["centers"]):
        body = body.cut(cq.Solid.makeCylinder(q[i], 12., (*center, -1.)))
    for i, center in enumerate(s["centers"]):
        rim, = [e for e in body.Edges() if e.geomType() == "CIRCLE"
                and math.dist(e.Center().toTuple(), (*center, s["caps"][i])) < 1e-7]
        c = q[i+2]
        body = body.fillet(c, [rim]) if s["kinds"][i] == "fillet" else body.chamfer(c, None, [rim])
    return body.rotate((0., 0., 0.), (1., 0., 0.), q[4]).translate((0., q[5], 0.))


def profile(shape, s, q, volume):
    world = describe(shape, volume)
    local = shape.translate((0., -q[5], 0.)).rotate((0., 0., 0.), (1., 0., 0.), -q[4])
    world["profiles"] = [geometry(local, volume, dict(
        radius=q[i], size=q[i+2], center=s["centers"][i], cap=s["caps"][i],
        treatment=s["kinds"][i]))["profile_error"] for i in range(2)]
    return world


def edit(row, p, path, factors):
    s = row["spec"]
    t = p.initial_theta(dtype=torch.float64)
    t = (t.detach()*t.new_tensor([*factors, 1., 1.])).requires_grad_()
    q = t.tolist()
    result = dict(q=q, factors=factors)
    row["edits"].append(result)
    result["stage"] = "reference"
    ref = reference(s, q)
    target = describe(ref, 1.)["volume"]
    ref = result["reference"] = profile(ref, s, q, target)
    if not (ref["valid"] and ref["solids"] == 1 and max(ref["profiles"]) < 1e-7):
        raise ValueError("OCCT control")
    result["stage"] = "capture"
    start = perf_counter()
    v, f, n, a, _, meta = p.forward_with_normals(t, circle_segments=48, mesh_dtype=t.dtype,
                                                retain_handle=True)
    result["seconds"] = perf_counter()-start
    h = meta.handle
    result["kinds"] = h.surface_census()
    result["mesh"] = measure(v.detach(), f, n.detach(), a)
    for mode in ("direct", "retained"):
        result["stage"] = mode
        if mode == "direct":
            p.export_step(t, path)
        else:
            path.write_bytes(h.export_step_bytes())
        result[mode] = profile(cq.importers.importStep(str(path)).val(), s, q, target)
    result["stage"] = "moments"
    m = p.plate_moments(t, circle_segments=48, pre_captured=h)
    result["native"] = dict(volume=m[0].item(), centroid=(m[1:]/m[0]).tolist())
    result["seeding"] = h.analytical_seeding_stats()
    result["stage"] = "done"


def good(e):
    if e["stage"] != "done":
        return False
    ref = e["reference"]
    for label in ("direct", "retained", "reference"):
        out = e[label]
        if not (out["valid"] and out["solids"] == 1 and out["kinds"] == ref["kinds"]
                and max(out["profiles"]) < 1e-7 and abs(out["volume"]/ref["volume"]-1.) < 1e-6
                and math.dist(out["centroid"], ref["centroid"]) < 1e-5
                and abs(e["native"]["volume"]/out["volume"]-1.) < 1e-8
                and math.dist(e["native"]["centroid"], out["centroid"]) < 1e-7):
            return False
    return (valid(e["mesh"]) and analytical(e["seeding"])
            and abs(e["mesh"]["signed_mm3"]/ref["volume"]-1.) < .01)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--reserved", action="store_true")
    parser.add_argument("--edits", action="store_true")
    args = parser.parse_args()
    data = dict(**header(), cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for s in cases(args.reserved):
            row = dict(spec=s, edits=[], ok=False)
            data["rows"].append(row)
            try:
                p = model(s)
                for factors in EDITS if args.edits else EDITS[:1]:
                    edit(row, p, Path(tmp)/"part.step", factors)
                row["ok"] = all(good(e) for e in row["edits"])
            except Exception as exc:
                row["error"] = repr(exc)[:500]
            print(len(data["rows"]), row["ok"], row.get("error", ""), flush=True)
            data["rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")

"""Screen concentric through and blind cuts, including order and moving floors."""
import argparse
from itertools import product
import json
import math
from pathlib import Path
import tempfile

import cadquery as cq
import torch

import solidgrad as dc
from probe_bore_finish import probe
from probe_bore_rims import describe, header, measure, valid, volume

NAMES = ("stem", "head", "depth")
INITIAL = (1.5, 2.75, 3.)


def cases():
    for rounded, low, reverse, count in product((False, True), (False, True), (False, True), (1, 2)):
        yield dict(rounded=rounded, low=low, reverse=reverse, count=count)


def target(s, q):
    r, R, d = q
    k = math.pi*s["count"]
    v = 3000.-10.*(4.-math.pi)*1.5**2*s["rounded"]-k*((10.-d)*r*r+d*R*R)
    return v, [-2.*k*r*(10.-d), -2.*k*R*d, -k*(R*R-r*r)]


def tools(s, q):
    r, R, d = q
    for x, y in [(5., 6.), (15., 9.)][:s["count"]]:
        cuts = [(r, 12., (x, y, -1.)), (R, d+1., (x, y, -1. if s["low"] else 10.-d))]
        yield from (reversed(cuts) if s["reverse"] else cuts)


def plan(s):
    m = dc.Model()
    q = [m.param(name, v) for name, v in zip(NAMES, INITIAL, strict=True)]
    part = m.cube(20., 15., 10.)
    if s["rounded"]:
        part = part.fillet_edges(1.5, direction=(0., 0., 1.))
    for r, h, xyz in tools(s, q):
        part = part - m.cylinder(r, h).translate(*xyz)
    p = m.compile(part)
    assert tuple(p.param_names) == NAMES
    return p


def reference(s, q):
    stock = cq.Workplane("XY").box(20., 15., 10., centered=False)
    if s["rounded"]:
        stock = stock.edges("|Z").fillet(1.5)
    body = stock.val()
    for r, h, xyz in tools(s, q):
        body = body.cut(cq.Solid.makeCylinder(r, h, xyz))
    return body


def run(row, path):
    s = row["spec"]
    expected, slopes = target(s, INITIAL)
    row.update(expected=expected, slopes=slopes, reference=describe(reference(s, INITIAL), expected))
    p = plan(s)
    t = p.initial_theta(dtype=torch.float64)
    try:
        p.export_step(t, path)
        row["direct"] = describe(cq.importers.importStep(str(path)).val(), expected)
    except (dc.SolidGradError, ValueError, RuntimeError) as exc:
        row["direct_error"] = repr(exc)
    try:
        v, f, n, a, _, meta = p.forward_with_normals(t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
        h = meta.handle
        row.update(mesh=measure(v.detach(), f, n.detach(), a), seeds=h.analytical_seeding_stats())
        row["closed"] = valid(row["mesh"])
    except dc.SolidGradError as exc:
        row["capture_error"] = repr(exc)
        return
    try:
        path.write_bytes(h.export_step_bytes())
        row["retained"] = describe(cq.importers.importStep(str(path)).val(), expected)
    except (dc.SolidGradError, ValueError, RuntimeError) as exc:
        row["retained_error"] = repr(exc)
    try:
        row["rates"] = torch.autograd.grad(volume(v, f), t)[0].tolist()
    except (dc.SolidGradError, RuntimeError) as exc:
        row["grad_error"] = repr(exc)
    try:
        mass = p.plate_moments(t, pre_captured=h, circle_segments=48)
        row["mass"] = mass.tolist()
        row["grad"] = torch.autograd.grad(mass[0], t)[0].tolist()
    except (dc.SolidGradError, RuntimeError) as exc:
        row["mass_error"] = repr(exc)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--motion", action="store_true")
    args = parser.parse_args()
    data = dict(**header(), q=INITIAL, rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for i, s in enumerate(cases()):
            row = dict(spec=s)
            data["rows"].append(row)
            if args.motion:
                p = plan(s)
                try:
                    probe(row, p, p.initial_theta(dtype=torch.float64), *target(s, INITIAL),
                          NAMES, (.3, -.4, .6))
                except dc.SolidGradError as exc:
                    row.update(ok=False, error=repr(exc))
                print(i, row["ok"], sum(r["ok"] for r in row.get("probes", [])), flush=True)
            else:
                run(row, Path(tmp)/"counterbore.step")
                print(i, row.get("closed"), row.get("rates"), row.get("capture_error", ""), flush=True)
            args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")

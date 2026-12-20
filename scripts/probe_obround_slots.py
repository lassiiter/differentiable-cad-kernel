"""Compare a line-and-arc extrusion with the corresponding through slot."""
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


def cases():
    for cut, split, angle, r in product((False, True), (False, True), (0., 27.), (1., 2.)):
        yield dict(cut=cut, split=split, angle=angle, q=[r, 6.])


def target(s, q):
    r, length = q
    k = -10. if s["cut"] else 12.
    return ((3000. if s["cut"] else 0.)+k*(math.pi*r*r+2.*length*r),
            [k*(math.tau*r+2.*length), k*2.*r])


def plan(s, *, pose=False):
    m = dc.Model()
    r, length = [m.param(k, v) for k, v in zip(("radius", "span"), s["q"], strict=True)]
    angle = m.param("angle", s["angle"]) if pose else s["angle"]
    x = 10.+m.param("shift", s["shift"]) if pose else 10.
    a = length/2.
    path = m.sketch().move_to(-a, -r).line_to(a, -r)
    if s["split"]:
        path.arc_to(a+r, 0., center=(a, 0.))
    path.arc_to(a, r, center=(a, 0.)).line_to(-a, r)
    if s["split"]:
        path.arc_to(-a-r, 0., center=(-a, 0.))
    path.arc_to(-a, -r, center=(-a, 0.))
    tool = path.extrude(12.).rotate(0., 0., angle).translate(x, 7.5, -1.)
    return m.compile(m.cube(20., 15., 10.)-tool if s["cut"] else tool)


def reference(s, q):
    r, length = q
    tool = cq.Workplane("XY").slot2D(length+2.*r, 2.*r, s["angle"]).extrude(12.).val().translate((10.+s.get("shift", 0.), 7.5, -1.))
    return cq.Solid.makeBox(20., 15., 10.).cut(tool) if s["cut"] else tool


def run(row, path):
    s = row["spec"]
    expected, slopes = target(s, s["q"])
    row.update(expected=expected, slopes=slopes, reference=describe(reference(s, s["q"]), expected))
    p = plan(s)
    t = p.initial_theta(dtype=torch.float64)
    try:
        p.export_step(t, path)
        row["direct"] = describe(cq.importers.importStep(str(path)).val(), expected)
    except (dc.SolidGradError, ValueError, RuntimeError) as exc:
        row["direct_error"] = repr(exc)[:450]
    try:
        v, f, n, a, _, meta = p.forward_with_normals(t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
        h = meta.handle
        row.update(mesh=measure(v.detach(), f, n.detach(), a), seeds=h.analytical_seeding_stats())
        row["oriented"] = valid(row["mesh"])
        row["rates"] = torch.autograd.grad(volume(v, f), t)[0].tolist()
        path.write_bytes(h.export_step_bytes())
        row["retained"] = describe(cq.importers.importStep(str(path)).val(), expected)
    except (dc.SolidGradError, ValueError, RuntimeError) as exc:
        row["error"] = repr(exc)[:450]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--motion", action="store_true")
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for i, spec in enumerate(cases()):
            row = dict(spec=spec)
            data["rows"].append(row)
            if args.motion:
                p = plan(spec)
                try:
                    probe(row, p, p.initial_theta(dtype=torch.float64), *target(spec, spec["q"]),
                          ("radius", "span"), (.3, -.4))
                except dc.SolidGradError as exc:
                    row.update(ok=False, error=repr(exc))
                print(i, sum(q["ok"] for q in row.get("probes", ())), row.get("error", ""), flush=True)
            else:
                run(row, Path(tmp)/"slot.step")
                print(i, row.get("oriented"), row.get("rates"), row.get("error", ""), flush=True)
            args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")

"""Measure geometry separately from the split-arc velocity tests."""
import math
from pathlib import Path
import tempfile
import json
import sys

import probe_obround_slots as slots
import torch

import solidgrad as dc


def measure(depth, cut, split, path_step):
    m = dc.Model()
    angle = m.param("angle", -21.)
    r = 1.7
    phi = math.radians(split)
    path = m.sketch().move_to(r, 0.)
    path.arc_to(r*math.cos(phi), r*math.sin(phi), center=(0., 0.))
    path.arc_to(-r, 0., center=(0., 0.)).close()
    tool = path.extrude(depth).rotate(0., 0., angle).translate(6., 5., -1.)
    p = m.compile(m.cube(12., 10., 10.)-tool if cut else tool)
    q = p.initial_theta(dtype=torch.float64)
    v, f, n, a, _, meta = p.forward_with_normals(
        q, circle_segments=48, mesh_dtype=q.dtype, retain_handle=True)
    mesh = slots.measure(v.detach(), f, n.detach(), a)
    vol = math.pi*r*r/2.
    target = (12.*10.-vol)*10. if cut else abs(depth)*vol
    tool = (slots.cq.Workplane("XY").moveTo(r, 0.).threePointArc((0., r), (-r, 0.))
            .close().extrude(depth).val().rotate((0., 0., 0.), (0., 0., 1.), -21.)
            .translate((6., 5., -1.)))
    ref = slots.cq.Solid.makeBox(12., 10., 10.).cut(tool) if cut else tool
    record = dict(reference=slots.describe(ref, target), depth=depth, cut=cut, split=split, mesh=mesh,
                  oriented=slots.valid(mesh), expected=target)
    for mode in ("direct", "retained"):
        try:
            if mode == "direct":
                p.export_step(q, path_step)
            else:
                path_step.write_bytes(meta.handle.export_step_bytes())
            part = slots.cq.importers.importStep(str(path_step)).val()
            record[mode] = slots.describe(part, target)
        except Exception as exc:
            record[mode] = dict(exception=repr(exc))
    return record


if __name__ == "__main__":
    data = dict(**slots.header(), rows=[])
    with tempfile.TemporaryDirectory() as folder:
        for cut, depth in [(False, 5.), (False, -5.), (True, 12.)]:
            for split in [39., 90., 123.]:
                row = measure(depth, cut, split, Path(folder)/"shape.step")
                data["rows"].append(row)
                print(depth, split, row["direct"].get("error"), flush=True)
                Path(sys.argv[1]).write_text(json.dumps(data, allow_nan=False)+"\n")

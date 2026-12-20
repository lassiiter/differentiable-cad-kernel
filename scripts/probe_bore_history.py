"""Do two separated cuts commute with finishing one bore?"""

import argparse
from itertools import product
import json
import math
from pathlib import Path
import tempfile

import cadquery as cq
import torch

import solidgrad as dc
from probe_bore_rims import describe, header, measure, reference, valid, volume


def run(row, path):
    r, c, other = 2., .5, 1.5
    shape, target, slope = reference(dict(row, radius=r, size=c))
    shape = shape.cut(cq.Solid.makeCylinder(other, 12., (15., 7., -1.)))
    target -= math.pi*other**2*10.
    row.update(target=target, occt=describe(shape, target), slope=slope)
    m = dc.Model()
    stock = m.cube(20., 15., 10.)
    if row["rounded"]:
        stock = stock.fillet_edges(1.5, direction=(0., 0., 1.))
    first = m.cylinder(m.param("r", r), 12.).translate(8., 7., -1.)
    second = m.cylinder(m.param("other", other), 12.).translate(15., 7., -1.)
    size = m.param("size", c)
    for action in row["order"]:
        if action == "F":
            finish = stock.chamfer_edges if row["treatment"] == "chamfer" else stock.fillet_edges
            stock = finish(size, near=(10., 7., 10.))
        else:
            stock = stock - (first if action == "A" else second)
    part = m.compile(stock)
    t = part.initial_theta(dtype=torch.float64)
    try:
        part.export_step(t, path)
        row["step"] = describe(cq.importers.importStep(str(path)).val(), target)
    except dc.SolidGradError as exc:
        row["step"] = dict(refusal=str(exc)[:400])
    try:
        v, f, n, a, _, meta = part.forward_with_normals(
            t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
        mesh = measure(v.detach(), f, n.detach(), a)
        row.update(mesh=mesh, valid=valid(mesh), seeding=meta.handle.analytical_seeding_stats())
        grad, = torch.autograd.grad(volume(v, f), t)
        row["rates"] = dict(zip(part.param_names, grad.tolist(), strict=True))
    except dc.SolidGradError as exc:
        row["refusal"] = str(exc)[:400]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for rounded, treatment, order in product((False, True), ("chamfer", "fillet"), ("ABF", "BAF", "AFB")):
            row = dict(rounded=rounded, treatment=treatment, order=order)
            try:
                run(row, Path(tmp)/"part.step")
            except Exception as exc:
                row["exception"] = repr(exc)[:400]
            data["rows"].append(row)
            print(rounded, treatment, order, row.get("step", {}).get("error"),
                  row.get("valid"), row.get("exception", ""), flush=True)
            args.output.write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")

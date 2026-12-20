"""Baseline for a finishing operation on a drilled plate, after the through cut."""

import argparse
from collections import Counter
import json
import math
import random
from pathlib import Path
import tempfile

import cadquery as cq
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
import torch

import solidgrad as dc
from probe_joined_solver import header
from probe_crossing_motion import volume
from validate_bore_arrays import measure, valid


def cases():
    for rounded in (False, True):
        for treatment in ("plain", "chamfer", "fillet"):
            for size in ((0.,) if treatment == "plain" else (.25, 1.)):
                yield dict(rounded=rounded, treatment=treatment, size=size)


def displaced(seed):
    """One full factorial with independently displaced drills and off-rim picks."""
    rng = random.Random(seed)
    for rounded in (False, True):
        for treatment in ("chamfer", "fillet"):
            for cap in (0., 10.):
                x, y = rng.uniform(6., 14.), rng.uniform(5., 10.)
                r, size = rng.uniform(1.25, 2.5), rng.uniform(.2, 1.1)
                angle = rng.uniform(0., math.tau)
                radial = r + rng.uniform(-.15, .15)
                near = [x + radial*math.cos(angle), y + radial*math.sin(angle),
                        cap + rng.uniform(-.15, .15)]
                yield dict(rounded=rounded, treatment=treatment, size=size,
                           center=[x, y], radius=r, cap=cap, near=near)


def outside():
    for rounded in (False, True):
        for treatment in ("chamfer", "fillet"):
            yield dict(rounded=rounded, treatment=treatment, size=.25,
                       outside=True, near=[8., 0., 10.])


def reference(row):
    r, c = row.get("radius", 2.), row["size"]
    x, y = row.get("center", (8., 7.))
    stock = cq.Workplane("XY").box(20., 15., 10., centered=False)
    if row["rounded"]:
        stock = stock.edges("|Z").fillet(1.5)
    bore = cq.Solid.makeCylinder(r, 12., (x, y, -1.))
    part = stock.val().cut(bore)
    rim = [e for e in part.Edges() if e.geomType() == "CIRCLE"
           and abs(e.Length()-math.tau*r) < 1e-8 and abs(e.Center().z-row.get("cap", 10.)) < 1e-8]
    if row.get("outside"):
        rim = [e for e in part.Edges() if e.geomType() == "LINE"
               and abs(e.Center().y) < 1e-8 and abs(e.Center().z-10.) < 1e-8]
    if len(rim) != 1:
        raise ValueError(len(rim))
    base = 3000.-math.pi*r*r*10.-(4.-math.pi)*1.5**2*10.*row["rounded"]
    if row["treatment"] == "chamfer":
        part = part.chamfer(c, None, rim)
        loss, slope = math.pi*(r*c*c+c**3/3.), math.pi*(2*r*c+c*c)
    elif row["treatment"] == "fillet":
        part = part.fillet(c, rim)
        a, b = 1.-math.pi/4., 5./3.-math.pi/2.
        loss, slope = math.pi*(2*r*c*c*a+c**3*b), math.pi*(4*r*c*a+3*c*c*b)
    else:
        loss = slope = 0.
    if row.get("outside"):
        # A rounded exterior propagates a tangent chain in OCCT. Only
        # the sharp stock has a simple single-edge volume formula.
        if row["rounded"]:
            return part, part.Volume(1e-10), None
        factor = .5 if row["treatment"] == "chamfer" else 1. - math.pi/4.
        loss, slope = 20.*factor*c*c, 40.*factor*c
    return part, base-loss, -slope


def describe(shape, target):
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape.wrapped, props, 1e-10)
    value = props.Mass()
    return dict(centroid=props.CentreOfMass().Coord(), valid=shape.isValid(), solids=len(shape.Solids()), volume=value,
                error=abs(value/target-1.), kinds=dict(Counter(f.geomType() for f in shape.Faces())))


def model(row):
    m = dc.Model()
    r = m.param("drill", row.get("radius", 2.))
    x, y = row.get("center", (8., 7.))
    stock = m.cube(20., 15., 10.)
    if row["rounded"]:
        stock = stock.fillet_edges(1.5, direction=(0., 0., 1.))
    part = stock-m.cylinder(r, 12.).translate(x, y, -1.)
    if row["treatment"] != "plain":
        size = m.param("finish", row["size"])
        apply = part.fillet_edges if row["treatment"] == "fillet" else part.chamfer_edges
        part = apply(size, near=row.get("near", (10., 7., 10.)))
    return m.compile(part)


def run(row, path):
    shape, target, slope = reference(row)
    row.update(target=target, slope=slope, occt=describe(shape, target))
    p = model(row)
    x = p.initial_theta(dtype=torch.float64)
    try:
        p.export_step(x, path)
    except dc.SolidGradError as exc:
        row["step"] = dict(refusal=str(exc)[:400])
    else:
        try:
            row["step"] = describe(cq.importers.importStep(str(path)).val(), target)
        except Exception as exc:
            row["step"] = dict(error_message=repr(exc)[:400])
    try:
        v, f, n, a, _, meta = p.forward_with_normals(x, circle_segments=48, mesh_dtype=x.dtype,
                                                     retain_handle=True)
        mesh = measure(v.detach(), f, n.detach(), a)
        row.update(mesh=mesh, valid=valid(mesh), seeding=meta.handle.analytical_seeding_stats())
        grad, = torch.autograd.grad(volume(v, f), x)
        row["rates"] = grad.tolist()
    except dc.SolidGradError as exc:
        row["refusal"] = str(exc)[:400]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--outside", action="store_true")
    group.add_argument("--seed", type=int, help="Run displaced drills instead of the original controls")
    args = parser.parse_args()
    rows = cases() if args.seed is None else displaced(args.seed)
    if args.outside:
        rows = outside()
    data = dict(**header(), cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for i, row in enumerate(rows):
            try:
                run(row, Path(tmp)/f"case{i}.step")
            except Exception as exc:
                row["exception"] = repr(exc)[:400]
            print(i, row.get("exception", ""), row.get("step", {}).get("error"), row.get("valid"),
                  row.get("rates"), flush=True)
            data["rows"].append(row)
            args.output.write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")

"""CPU smoke matrix over every public CAD DAG node, checked against independent solids."""

import argparse
from collections import Counter
import json
import math
from pathlib import Path
import re

import cadquery as cq
import solidgrad
import numpy as np
import torch
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.Geom import Geom_BezierSurface
from OCP.gp import gp_Pnt
from OCP.TColgp import TColgp_Array2OfPnt

from geometry import central
from models import LABELS, SCRATCH, UNITS, environment, exact, measure, moments, serialize

# Each row exercises a parameter of the operation itself, except fixed-topology
# booleans and loft, for which we vary an input dimension or placement.
START = dict(Cube=19., Cylinder=6., Sphere=7., Cone=4., Torus=2., Wedge=19., Prism=7., BicubicBlock=2.,
             Extrude=4., Revolve=6., Loft=12., SweepCircle=2., SweepHelix=1.,
             Union=9., Difference=4., Intersection=9., Fillet=1.5, Chamfer=1.5,
             Shell=1.5, ShellOpen=1.5, Translate=4., Rotate=23., Scale=1.25,
             Mirror=4., EdgeBlend=1.5, LinearPattern=26., CircularPattern=275., RotateAxis=23.)
SEGMENTS = 128
STEPS = [1e-4, 5e-5]
LIMITS = dict(mesh=dict(volume_rel=.001, area_rel=.001, center_mm=.005, covariance_mm2=.05),
              step=dict(volume_rel=1e-6, area_rel=1e-6, center_mm=1e-5, covariance_mm2=1e-4),
              rebuilt=dict(atol=1e-7, rtol=1e-5), frozen=dict(atol=1e-7, rtol=1e-5),
              occt=dict(atol=1e-6, rtol=.002))


def build(kind, t, m=None):
    """CadQuery reference if m is absent. All lengths in mm, angles in degrees."""
    box = m.cube if m else cq.Solid.makeBox
    if kind == "Cube":
        return box(t, 15, 10)
    if kind == "Cylinder":
        return m.cylinder(t, 15) if m else cq.Solid.makeCylinder(t, 15)
    if kind == "Sphere":
        return m.sphere(t) if m else cq.Solid.makeSphere(t, angleDegrees1=-90)
    if kind == "Cone":
        return m.cone(7, t, 15) if m else cq.Solid.makeCone(7, t, 15)
    if kind in ("Torus", "SweepCircle"):
        if not m:
            return cq.Solid.makeTorus(10, t)
        if kind == "Torus":
            return m.torus(10, t)
        return m.sweep_circle(t, 10, profile_segments=16, path_segments=48)
    if kind == "Wedge":
        return (m.wedge(t, 15, 10) if m else cq.Workplane("XZ")
                .polyline([(0, 0), (t, 0), (0, 10)]).close().extrude(-15).val())
    if kind == "Prism":
        return m.prism(7, t, 10) if m else cq.Workplane("XY").polygon(7, 2*t).extrude(10).val()
    if kind == "BicubicBlock":
        offsets = [t, -1., .5, 1.5]
        if m:
            return m.bicubic_block(12., 10., 10., offsets)
        net = TColgp_Array2OfPnt(1, 4, 1, 4)
        for i in range(4):
            for j in range(4):
                interior = i in (1, 2) and j in (1, 2)
                dz = offsets[(i-1)+2*(j-1)] if interior else 0.
                net.SetValue(i+1, j+1, gp_Pnt(4.*i, 10.*j/3., 10.+dz))
        roof = cq.Face(BRepBuilderAPI_MakeFace(Geom_BezierSurface(net), 1e-7).Face())
        sides = [f for f in box(12, 10, 10).Faces() if f.normalAt().z < .5]
        return cq.Solid.makeSolid(cq.Shell.makeShell([*sides, roof]))
    if kind == "Extrude":
        if m:
            return m.sketch().rect(0, 0, 20, 15).circle_hole(8, 7, t).extrude(10)
        return box(20, 15, 10).cut(cq.Solid.makeCylinder(t, 12, (8, 7, -1)))
    if kind == "Revolve":
        return (m.revolve([(0, 0), (t, 0), (4, 15), (0, 15)]) if m
                else cq.Solid.makeCone(t, 4, 15))
    if kind == "Loft":
        if m:
            return m.loft([dict(origin=(0, 0, z), points=[(0, 0), (w, 0), (w, 10), (0, 10)])
                           for z, w in [(0, 20), (15, t)]])
        return (cq.Workplane("XZ").polyline([(0, 0), (20, 0), (t, 15), (0, 15)])
                .close().extrude(-10).val())
    if kind == "SweepHelix":
        if m:
            return m.sweep_helix(t, 8, 6, 12, 2, profile_segments=12, path_segments=64)
        path = cq.Wire.makeHelix(6, 12, 8)
        plane = cq.Plane((8, 0, 0), (1, 0, 0), (0, 8, 6/(2*math.pi)))
        return cq.Workplane(plane).circle(t).sweep(path, isFrenet=True).val()

    base = box(20, 15, 10)
    if kind in ("Union", "Intersection"):
        tool = box(16, 14, 8)
        if m:
            other = tool.translate(t, 5, 4)
            return base | other if kind == "Union" else base & other
        other = tool.translate((t, 5, 4))
        return base.fuse(other) if kind == "Union" else base.intersect(other)
    if kind == "Difference":
        if m:
            return base - m.cylinder(t, 12).translate(8, 7, -1)
        return base.cut(cq.Solid.makeCylinder(t, 12, (8, 7, -1)))
    if kind in ("Fillet", "Chamfer", "EdgeBlend"):
        if m:
            if kind == "EdgeBlend":
                return base.fillet_edges(t, direction=(0, 0, 1))
            return base.fillet(t) if kind == "Fillet" else base.chamfer(t)
        edges = cq.Workplane(obj=base).edges("|Z" if kind == "EdgeBlend" else None)
        return (edges.chamfer(t) if kind == "Chamfer" else edges.fillet(t)).val()
    if kind in ("Shell", "ShellOpen"):
        if m:
            if kind == "Shell":
                return base.shell(t)
            return base.shell_open(t, [dict(point=(10, 7.5, 10), normal=(0, 0, 1))])
        height = 10-2*t if kind == "Shell" else 10
        return base.cut(box(20-2*t, 15-2*t, height, (t, t, t)))
    if kind == "Translate":
        return base.translate(t, 2, -3) if m else base.translate((t, 2, -3))
    if kind == "Rotate":
        return base.rotate(0, t, 0) if m else base.rotate((0, 0, 0), (0, 1, 0), t)
    if kind == "Scale":
        return base.scale(t, .8, 1.4) if m else box(20*t, 12, 14)
    if kind == "Mirror":
        return base.mirror((t, 0, 0), (1, 0, 0)) if m else base.mirror("YZ", (t, 0, 0))
    if kind == "RotateAxis":
        return (base.rotate_axis((1, 2, 3), t, origin=(2, 3, 4)) if m
                else base.rotate((2, 3, 4), (3, 5, 7), t))
    if kind == "LinearPattern":
        if m:
            return base.linear_pattern((1, 0, 0), 3, t)
        return cq.Compound.makeCompound([base.translate((k*t, 0, 0)) for k in range(3)])
    if kind == "CircularPattern":
        if m:
            return base.translate(25, 0, 0).circular_pattern(3, angle_deg=t)
        body = base.translate((25, 0, 0))
        return cq.Compound.makeCompound([body.rotate((0, 0, 0), (0, 0, 1), k*t/3) for k in range(3)])
    raise KeyError(kind)


def reference(kind, t):
    shape = build(kind, float(t))
    if not shape.isValid() or not shape.Solids():
        raise ValueError("Invalid OCCT reference")
    return shape


def physical(values, area, target, target_area, field):
    delta = values - target
    error = dict(volume_rel=abs(delta[0]/target[0]), area_rel=abs(area/target_area-1),
                 center_mm=np.linalg.norm(delta[1:4]), covariance_mm2=max(abs(delta[4:])))
    return dict(moments=values, area_mm2=area, error=error,
                ok=all(v <= LIMITS[field][k] for k, v in error.items()))


def step_check(p, x, path, ref):
    p.export_step(x, path)
    zeros = sum(float(value) == 0 for value in re.findall(
        r"= VECTOR\([^;]+?,\s*([-+.0-9Ee]+)\);", path.read_text()))
    parts = cq.importers.importStep(str(path)).vals()
    shape = cq.Compound.makeCompound(parts)
    count = len(shape.Solids())
    valid = shape.isValid() and count == len(ref.Solids()) and len(shape.Shells()) == len(ref.Shells())
    row = dict(ok=False, valid=valid, solids=count, shells=len(shape.Shells()), zero_vectors=zeros)
    if valid:
        row.update(physical(exact(shape), shape.Area(), exact(ref), ref.Area(), "step"))
        row["ok"] &= zeros == 0
    return row


def mesh_check(p, x, ref):
    v, f, _ = p(torch.tensor(x, dtype=torch.float64), circle_segments=SEGMENTS)
    y = moments(v, f).numpy()
    a, b, c = v[f.long()].unbind(1)
    areas = torch.linalg.cross(b-a, c-a).norm(dim=1).numpy()/2
    counts = Counter((i, j) for tri in f.tolist() for i, j in zip(tri, tri[1:]+tri[:1]))
    bad = sum(n != 1 or counts[j, i] != 1 for (i, j), n in counts.items())
    row = physical(y, areas.sum(), exact(ref), ref.Area(), "mesh")
    row.update(vertices=len(v), triangles=len(f), min_area=areas.min(), bad_directed_edges=bad)
    row["ok"] &= bad == 0 and areas.min() > 1e-12 and y[0] > 0
    return row


def derivative(p, x, kind, oracle, steps):
    if oracle == "frozen":
        cap = p.capture(x, circle_segments=SEGMENTS)
        f = np.frombuffer(cap.triangles_u32_bytes(), np.uint32).reshape(-1, 3)
        faces = torch.from_numpy(f.astype(np.int64))

        def fn(t):
            raw = cap.evaluate_frozen_f64_bytes(t.tolist())
            v = torch.from_numpy(np.frombuffer(raw, np.float64).copy().reshape(-1, 3))
            return moments(v, faces).numpy()
    elif oracle == "occt":
        def fn(t):
            return exact(reference(kind, t[0]))
    else:
        def fn(t):
            return measure(p, t, SEGMENTS)
    return np.stack([central(fn, x, h)[:, 0] for h in steps])


def attempt(fn):
    try:
        return fn()
    except Exception as exc:
        return dict(ok=False, exception=repr(exc))


def run(kind, value, frozen_steps=STEPS):
    x = np.array([value])
    ref = reference(kind, value)
    m = solidgrad.Model()
    p = m.compile(build(kind, m.param("t", value), m))
    row = dict(parameter=value, reference=exact(ref), area_mm2=ref.Area(),
               shells=len(ref.Shells()), solids=len(ref.Solids()))
    row["step"] = attempt(lambda: step_check(p, x, SCRATCH / f"{kind}.step", ref))
    row["mesh"] = attempt(lambda: mesh_check(p, x, ref))
    jac = attempt(lambda: measure(p, x, SEGMENTS, True)[1][:, 0])
    row["autograd"] = jac
    for oracle in ("frozen", "rebuilt", "occt"):
        steps = frozen_steps if oracle == "frozen" else STEPS
        fd = attempt(lambda: derivative(p, x, kind, oracle, steps))
        if isinstance(fd, dict):
            row[oracle] = fd
        elif isinstance(jac, dict):
            row[oracle] = dict(ok=False, fd=fd)
        else:
            lim = LIMITS[oracle]
            ratio = abs(jac-fd)/(lim["atol"]*UNITS + lim["rtol"]*abs(fd))
            row[oracle] = dict(ok=bool((ratio <= 1).all()), fd=fd, max_ratio=ratio.max(),
                               failures=np.argwhere(ratio > 1))
    row["ok"] = all(row[k]["ok"] for k in ("step", "mesh", "frozen", "rebuilt", "occt"))
    return row


def main(path, selected, frozen_steps):
    SCRATCH.mkdir(exist_ok=True, parents=True)
    src = Path("crates/solidgrad-core/src/program.rs").read_text(encoding="utf8")
    variants = re.findall(r"^    (\w+) \{", src.split("pub enum NodeOp {")[1].split("\n}")[0], re.M)
    if set(variants) != set(START):
        raise ValueError(f"Update operation coverage for {set(variants) ^ set(START)}")
    data = dict(environment=environment(), segments=SEGMENTS, steps=STEPS, frozen_steps=frozen_steps,
                limits=LIMITS,
                observables=LABELS, units=UNITS, operations={})
    for kind in selected or variants:
        r = attempt(lambda: run(kind, START[kind], frozen_steps))
        data["operations"][kind] = r
        print(kind, [k for k, v in r.items() if isinstance(v, dict) and not v["ok"]],
              r.get("exception", ""), flush=True)
        path.write_text(json.dumps(data, default=serialize, allow_nan=False, indent=2)+"\n", encoding="utf8")
    return int(any(not r["ok"] for r in data["operations"].values()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("cases", nargs="*")
    parser.add_argument("--frozen-steps", nargs="+", type=float, default=STEPS)
    args = parser.parse_args()
    raise SystemExit(main(args.output, args.cases, args.frozen_steps))

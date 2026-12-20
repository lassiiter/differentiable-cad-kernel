"""Measure diameter endpoints and circular trims for split half-disk tools and cuts."""
import argparse
from itertools import product
import json
import math
from pathlib import Path
import tempfile

import cadquery as cq
from OCP.BRepAdaptor import BRepAdaptor_Surface
import torch

import solidgrad as dc
from probe_bore_finish import probe
from probe_bore_rims import describe, header, measure, valid, volume
from validate_loft_motion import vectors


def cases():
    for depth, split in product((5., -5., 12.), (39., 90., 123.)):
        yield dict(group="original", depth=depth, split=split, radius=1.7, angle=-21.,
                   reverse=False, center=[6., 5.])
    for radius, angle, reverse, split in product((.85, 2.15), (-37., 17., 52.), (True, False), (48., 119.)):
        yield dict(group="expanded", depth=12., split=split, radius=radius, angle=angle,
                   reverse=reverse, center=[6.35, 4.73])
    for gap, reverse in product((.12, .002, .0005, .00005), (False, True)):
        yield dict(group="clearance", depth=12., split=73., radius=1.7, angle=-21.,
                   reverse=reverse, center=[12.-1.7-gap, 5.], gap=gap)


def inspect(path, target):
    part = cq.importers.importStep(str(path)).val()
    record = describe(part, target)
    walls = record["walls"] = []
    for face in part.Faces():
        if face.geomType() != "CYLINDER":
            continue
        s = BRepAdaptor_Surface(face.wrapped)
        cylinder = s.Cylinder()
        edges = [e for e in face.Edges() if e.geomType() == "CIRCLE"]
        walls.append(dict(sweep=s.LastUParameter()-s.FirstUParameter(),
                          center=cylinder.Location().Coord(), radius=cylinder.Radius(),
                          axis=cylinder.Axis().Direction().Coord(), area=face.Area(),
                          circles=[[e.Center().z, e.radius(), e.Length()] for e in edges]))
    return record


def run(row, path, motion=False):
    s = row["spec"]
    radius, angle, depth = s["radius"], s["angle"], s["depth"]
    cx, cy = s["center"]
    cut = depth == 12.
    area = math.pi*radius**2/2.
    target = 10.*(120.-area) if cut else abs(depth)*area
    row["target"] = target
    tool = (cq.Workplane("XY").moveTo(radius, 0.).threePointArc((0., radius), (-radius, 0.))
            .close().extrude(depth).val().rotate((0., 0., 0.), (0., 0., 1.), angle)
            .translate((cx, cy, -1.)))
    ref = cq.Solid.makeBox(12., 10., 10.).cut(tool) if cut else tool
    row["reference"] = describe(ref, target)
    m = dc.Model()
    r = m.param("radius", radius)
    a = m.param("angle", angle)
    start = -r if s["reverse"] else r
    phi = math.radians(s["split"])
    sketch = m.sketch().move_to(start, 0.)
    sketch.arc_to(r*math.cos(phi), r*math.sin(phi), center=(0., 0.), ccw=not s["reverse"])
    sketch.arc_to(-start, 0., center=(0., 0.), ccw=not s["reverse"]).close()
    tool = sketch.extrude(depth).rotate(0., 0., a).translate(cx, cy, -1.)
    p = m.compile(m.cube(12., 10., 10.)-tool if cut else tool)
    t = p.initial_theta(dtype=torch.float64)
    if motion:
        factor = -10. if cut else abs(depth)
        probe(row, p, t, target, [factor*math.pi*radius, 0.], ("radius", "angle"), (.3, -.7))
        return
    try:
        p.export_step(t, path)
        row["direct"] = inspect(path, target)
    except Exception as e:
        row["direct_error"] = repr(e)[:400]
    v, f, n, attr, _, meta = p.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    h = meta.handle
    row["mesh"] = measure(v.detach(), f, n.detach(), attr)
    row["oriented"] = valid(row["mesh"])
    row["seeds"] = h.analytical_seeding_stats()
    try:
        path.write_bytes(h.export_step_bytes())
        row["retained"] = inspect(path, target)
    except Exception as e:
        row["retained_error"] = repr(e)[:400]
    c, b = math.cos(math.radians(angle)), math.sin(math.radians(angle))
    ends = (0., 10.) if cut else (-1., depth-1.)
    corners = t.new_tensor([[cx+k*radius*c, cy+k*radius*b, z] for k, z in product((-1, 1), ends)])
    distances, indices = torch.cdist(corners, v.detach(), compute_mode="donot_use_mm_for_euclid_dist").min(dim=1)
    row["endpoints"] = distances.tolist()
    row["rates"] = torch.autograd.grad(volume(v, f), t)[0].tolist()
    expected = t.new_tensor([[[k*c, k*b, 0.], [-k*radius*b*math.pi/180., k*radius*c*math.pi/180., 0.]]
                             for k, _ in product((-1, 1), ends)])
    motion = torch.stack([vectors(h.forward_velocities_bytes(i))[indices] for i in range(2)], dim=1)
    row["endpoint_speed_error"] = float((expected-motion).abs().max())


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
            try:
                run(row, Path(tmp)/"half.step", args.motion)
            except Exception as e:
                row["error"] = repr(e)[:400]
            print(i, sum(p["ok"] for p in row.get("probes", [])) if args.motion else row.get("direct", {}).get("error"),
                  row.get("endpoint_speed_error"),
                  row.get("error", row.get("direct_error", "")), flush=True)
            args.output.write_text(json.dumps(data, allow_nan=False)+"\n")

"""Inspect the trims of two accepted, barely overlapping bores."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

import cadquery as cq
import solidgrad as dc
import solidgrad._solidgrad

from probe_rounded_clearance import target


def describe(body, offset):
    # In the X interval of the side blend there should be an intersection
    # with the lateral cylinder at both stock ends. Inspect each such trim.
    edges = []
    for f in body.Faces():
        if f.geomType() != "CYLINDER" or abs(f._geomAdaptor().Cylinder().Radius()-1.) > 1e-7:
            continue
        for edge in f.Edges():
            middle = edge.positionAt(.5)
            x, y, z = middle.toTuple()
            h = min(z, 8-z)
            radius = ((3.5+offset-x)**2 + (8-y)**2)**.5
            planar = x >= 2.5
            expected_h = 0. if planar else 2.5 - (2.5**2-(2.5-x)**2)**.5
            adjacent = [g.geomType() for g in body.Faces() if not g.isSame(f)
                        and any(e.isSame(edge) for e in g.Edges())]
            edges.append(dict(curve=edge.geomType(), neighbors=adjacent, midpoint=[x, y, z],
                              radial_error_mm=abs(radius-1), height_error_mm=abs(h-expected_h) if adjacent else None))
    return dict(valid=body.isValid(), volume_error_mm3=body.Volume(1e-10)-target(offset, 16.),
                counts=dict(Counter(e.geomType() for e in body.Edges())), edges=edges)


def run(offset, path):
    u = 3.5+offset
    m = dc.Model()
    stock = m.cube(12., 16., 8.).fillet(2.5)
    drill = m.cylinder(m.param("b", 1.), 10., segments=48).translate(u, 8., -1.)
    p = m.compile(stock.difference(drill))
    stock_ref = cq.Workplane("XY").box(12, 16, 8, centered=(False, False, False)).edges().fillet(2.5).val()
    tool = cq.Solid.makeCylinder(1, 10, (u, 8, -1))
    result = dict(offset=offset, occt=describe(stock_ref.cut(tool), offset))
    try:
        result["dcad"] = describe(cq.importers.importStep(str(p.export_step([1.], path))).val(), offset)
    except dc.CadBuildError as exc:
        result["dcad"] = dict(refused=str(exc)[:450])
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        data = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                    sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                    rows=[run(offset, Path(folder)/"body.step") for offset in (-.0001, -.001)])
    args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")

"""Construct the same three holes directly in OCCT, independently of dcad export."""

import argparse
import importlib.metadata
import json
from pathlib import Path
import subprocess
import tempfile

import cadquery as cq
import numpy as np
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.Geom import Geom_BezierSurface
from OCP.gp import gp_Pnt
from OCP.TColgp import TColgp_Array2OfPnt

from validate_three_bores import cases, reference


def construct(x, order):
    net = TColgp_Array2OfPnt(1, 4, 1, 4)
    for i in range(4):
        for j in range(4):
            dz = x[i+2*(j-1)] if 1 <= i <= 2 and 1 <= j <= 2 else 0.
            net.SetValue(i+1, j+1, gp_Pnt(i*4., j*10./3., x[0]+dz))
    top = cq.Face(BRepBuilderAPI_MakeFace(Geom_BezierSurface(net), 1e-7).Face())
    sides = [f for f in cq.Solid.makeBox(12, 10, x[0]).Faces() if f.normalAt().z < .5]
    stock = cq.Solid.makeSolid(cq.Shell.makeShell([*sides, top]))
    if not stock.isValid():
        raise ValueError("invalid stock")
    for i in order:
        a, b, r = x[5+3*i:8+3*i]
        tool = cq.Solid.makeCylinder(r, 30., (a, b, -5.))
        cut = BRepAlgoAPI_Cut(stock.wrapped, tool.wrapped)
        if not cut.IsDone():
            raise ValueError(f"failed cut {i}")
        stock = cq.Shape.cast(cut.Shape())
    return stock.rotate((0, 0, 0), (1, 0, 0), x[-2]).rotate((0, 0, 0), (0, 0, 1), x[-1])


def inspect(shape, x):
    v, c = reference(x)
    error = float(abs(shape.Volume(1e-9)/v-1))
    center = float(np.linalg.norm(np.array(shape.Center().toTuple())-c))
    wires = sorted(len(f.innerWires()) for f in shape.Faces() if f.innerWires())
    valid = shape.isValid() and len(shape.Solids()) == 1
    return dict(valid=valid, volume_rel=error, center_mm=center, inner_loops=wires,
                ok=valid and error < 1e-6 and center < 1e-5 and wires == [3, 3])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  occt=importlib.metadata.version("cadquery-ocp"), cadquery=importlib.metadata.version("cadquery"),
                  rows=[])
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        path = str(Path(tmp)/"bores.step")
        for group in ("dev", "reserved"):
            for case in cases(group):
                for edit in (0., .2):
                    x, order = case["x"].copy(), case["order"]
                    x[7+3*order[-1]] += edit
                    row = dict(group=group, id=case["id"], x=x, order=order, edit=edit, ok=False)
                    try:
                        solid = construct(x, order)
                        row["direct"] = inspect(solid, x)
                        solid.exportStep(path)
                        row["step"] = inspect(cq.importers.importStep(path).val(), x)
                        row["ok"] = row["direct"]["ok"] and row["step"]["ok"]
                    except Exception as exc:
                        row["error"] = repr(exc)[:400]
                    report["rows"].append(row)
                    args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
                    print(group, case["id"], order, edit, row["ok"], row.get("error", ""), flush=True)
    raise SystemExit(int(not all(r["ok"] for r in report["rows"])))

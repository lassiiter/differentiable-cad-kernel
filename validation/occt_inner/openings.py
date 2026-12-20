"""Planar through openings. Compare sketch, Boolean and equivalent constructions."""
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np

from arc_material import boundary
from models import environment, SCRATCH, serialize
from operations import attempt, mesh_check, step_check
from tolerances import inspect

NAMES = ["height", "width", "length", "x", "y", "fillet"]
X = np.array([12., 10., 8., -7., 2., 1.])
CASES = ["rectangle", "boolean", "pentagon", "triangle", "pair", "skew"]
ROUTES = ["fillet", "fillet_edges", "edge_blend"]


def points(kind, w, l, x, y):
    polygon = {
        "triangle": [(-.5,-.5), (.5,-.5), (-.15,.5)],
        "pentagon": [(-.5,-.5), (.5,-.5), (.5,.15), (.1,.5), (-.5,.5)],
        "skew": [(-.5,-.5), (.3,-.5), (.5,.5), (-.3,.5)],
    }.get(kind, [(-.5,-.5), (.5,-.5), (.5,.5), (-.5,.5)])
    return [(x+w*a, y+l*b) for a, b in polygon]


def program(kind, values, route="fillet", rotate_first=False):
    m = solidgrad.Model()
    h, w, l, x, y, r = [m.param(key, float(v)) for key, v in zip(NAMES, values)]
    stock = m.sketch().rect(-24., -16., 48., 32.)
    if kind == "boolean":
        body = stock.extrude(h)-m.cube(w, l, h+4.).translate(x-w/2, y-l/2, -2.)
    else:
        if kind in ("rectangle", "pair"):
            stock.rect_hole(x-w/2, y-l/2, w, l)
        else:
            stock.polygon_hole(points(kind, w, l, x, y))
        if kind == "pair":
            stock.rect_hole(6., -8., 8., 12.)
        body = stock.extrude(h)
    if route and not rotate_first:
        body = getattr(body, route)(r)
    if len(values)==7:
        body = body.rotate_axis((1., -2., 3.), m.param("angle", float(values[6])))
    if route and rotate_first:
        body = getattr(body, route)(r)
    return m.compile(body)


def reference(kind, z, blend=True):
    h, w, l, x, y, r = map(float, z[:6])
    stock = cq.Workplane("XY").rect(48.,32.).extrude(h)
    if kind in ("boolean", "rectangle", "pair"):
        tool = cq.Solid.makeBox(w,l,h+2.,(x-w/2,y-l/2,-1.))
    else:
        tool = cq.Workplane("XY", origin=(0.,0.,-1.)).polyline(points(kind,w,l,x,y)).close().extrude(h+2.).val()
    stock = stock.cut(tool)
    if kind == "pair":
        stock = stock.cut(cq.Solid.makeBox(8.,12.,h+2.,(6.,-8.,-1.)))
    ref = stock.edges().fillet(r).val() if blend else stock.val()
    if len(z)==7:
        ref = ref.rotate((0.,0.,0.),(1.,-2.,3.),float(z[6]))
    assert ref.isValid() and len(ref.Solids())==len(ref.Shells())==1
    return ref


def compare(kind, z, route, rotate_first=False, p=None):
    ref = reference(kind, z, bool(route))
    if p is None:
        p = program(kind, z, route, rotate_first)
    path = SCRATCH/f"opening_{kind}.step"
    row = dict(reference_volume=ref.Volume(), reference_area=ref.Area(),
               step=attempt(lambda: step_check(p,z,path,ref)), mesh=attempt(lambda: mesh_check(p,z,ref)))
    if row["step"].get("valid"):
        out = cq.importers.importStep(str(path)).val()
        a, b = boundary(out,ref), boundary(ref,out)
        tol = inspect(out)
        row["boundary"] = dict(to_ref=a, from_ref=b, imported=tol,
                               ok=max(a["max_mm"],b["max_mm"])<1e-6 and tol["max_mm"]<1e-5)
    row["ok"] = all(row.get(k,{}).get("ok") for k in ("step","mesh","boundary"))
    return row


if __name__ == "__main__":
    data = dict(environment=environment(), segments=128, parameters=NAMES, cases=[])
    for kind in CASES:
        for route in ([None, *ROUTES] if "--all" in sys.argv[2:] else [None, "fillet"]):
            row = attempt(lambda: compare(kind, X, route))
            row.update(kind=kind, route=route, x=X)
            data["cases"].append(row)
            print(kind,route,row["ok"],row.get("exception",row.get("step",{}).get("exception","")),flush=True)
            Path(sys.argv[1]).write_text(json.dumps(data,indent=2,default=serialize,allow_nan=False)+"\n")
    raise SystemExit(int(not all(row["ok"] for row in data["cases"])))

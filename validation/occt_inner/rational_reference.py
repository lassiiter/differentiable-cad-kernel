"""Check scale invariance and endpoint derivatives against OCCT."""
import json
import math
from pathlib import Path
import sys

import OCP
import cadquery as cq
import numpy as np
from OCP.Geom import Geom_BSplineSurface
from OCP.TColgp import TColgp_Array2OfPnt
from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal, TColStd_Array2OfReal
from OCP.gp import gp_Pnt, gp_Vec

from fixture_summary import text
from patch_second import array, parse

OUT = Path("docs/results/occt_inner/fixtures")


def weighted(grid, u, v, p, q):
    poles = TColgp_Array2OfPnt(1, len(grid), 1, len(grid[0]))
    weights = TColStd_Array2OfReal(1, len(grid), 1, len(grid[0]))
    for i,row in enumerate(grid, 1):
        for j,(x,y,z,w) in enumerate(row, 1):
            poles.SetValue(i,j,gp_Pnt(x,y,z))
            weights.SetValue(i,j,w)
    def mult(k, d):
        return array(TColStd_Array1OfInteger, [d+1]+[1]*(len(k)-2)+[d+1])
    return Geom_BSplineSurface(poles, weights, array(TColStd_Array1OfReal,u),
                               array(TColStd_Array1OfReal,v), mult(u,p), mult(v,q), p,q)


def cylinder(rational):
    w = math.sqrt(.5) if rational else 1.
    pts = [[(x,y,z,a) for z in [0.,12.]] for x,y,a in [(7.,0.,1.),(7.,7.,w),(0.,7.,1.)]]
    return weighted(pts,[-2.,3.],[1.,4.],2,1)


def sample(s,u,v):
    p, du, dv = gp_Pnt(), gp_Vec(), gp_Vec()
    s.D1(u,v,p,du,dv)
    normal = du.Crossed(dv).Normalized()
    return [x.Coord() for x in (p,du,dv,normal)]


def compare(data):
    rational, polynomial = cylinder(True), cylinder(False)
    rows = []
    for line in data.splitlines():
        if " first=" in line:
            continue
        values = parse(line)
        if "t" in values:
            t = values["t"]
            pos, tangent, *_ = sample(rational,t,1.)
            expected = dict(arc=pos, tangent=tangent, polynomial=sample(polynomial,t,1.)[1],
                            inserted=pos)
        else:
            expected = dict(zip(("point","du","dv","normal"),sample(rational,*values["uv"])))
        errors = {k:float(np.linalg.norm(np.subtract(values[k],v))) for k,v in expected.items()}
        rows.append(dict(native=values, reference=expected, errors=errors, ok=max(errors.values())<1e-11))
    assert len(rows)==33
    peak = {key:max(r["errors"].get(key,0.) for r in rows)
            for key in sorted({k for r in rows for k in r["errors"]})}
    return dict(peak=peak, misses=sum(not r["ok"] for r in rows), samples=rows,
                lifts=[line for line in data.splitlines() if " first=" in line])


if __name__ == "__main__":
    n = int(sys.argv[1])
    report = dict(ocp=OCP.__version__, cadquery=cq.__version__, numpy=np.__version__)
    if n==129:
        report["before"] = compare(text("rat_before129.log"))
        report["tests"] = text("n129.log")
        assert "26 passed; 0 failed" in report["tests"]
    else:
        report["before"] = json.loads((OUT/"rational129.json").read_text())["after"]
    report["after"] = compare(text(f"rat_after{n}.log"))
    for label in ["before","after"]:
        print(label, report[label]["misses"],report[label]["peak"],report[label]["lifts"][0])
    assert not report["after"]["misses"]
    if n>129:
        assert len(report["after"]["lifts"])==3 and all(
            "first=Ok(true) second=Ok(true)" in line for line in report["after"]["lifts"])
    (OUT/f"rational{n}.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")

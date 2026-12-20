"""Probe complete frustum and tab Booleans independently of SSI accuracy."""
import json
import sys
from pathlib import Path

import cadquery as cq
import solidgrad

from arc_material import boundary
from models import environment

OUT = Path("docs/results/occt_inner/fixtures")


def one(a,b,angle,op,depth,path):
    h = 40.
    width = 8.
    o = (19.-depth, -width/2, 17.)
    ref = cq.Solid.makeCone(a,b,h)
    tool = cq.Solid.makeBox(18.,width,6.,o)
    ctrl = dict(union=ref.fuse, difference=ref.cut, intersection=ref.intersect)[op](tool)
    assert ctrl.isValid() and len(ctrl.Solids())==1
    m = solidgrad.Model()
    part = m.cone(a,b,h,segments=64).rotate(0.,0.,angle)
    tab = m.cube(18.,width,6.).translate(*o)
    p = m.compile(getattr(part,op)(tab))
    row = dict(a=a,b=b,angle=angle,op=op,origin=o,expected=ctrl.Volume(),
               hyperbolas=sum(e.geomType()=="HYPERBOLA" for e in ctrl.Edges()))
    marker = b"keep previous artifact"
    path.write_bytes(marker)
    try:
        p.export_step([],path)
    except solidgrad._solidgrad.SolidGradError as e:
        return dict(**row,error=str(e),status="refused" if path.read_bytes()==marker else "overwritten")
    roots = cq.importers.importStep(str(path)).vals()
    if len(roots)!=1:
        return dict(**row,status="incomplete",roots=len(roots))
    s, = roots
    valid = s.isValid() and len(s.Solids())==len(s.Shells())==1
    gaps = [boundary(x,y)["max_mm"] for x,y in ((s,ctrl),(ctrl,s))] if valid else []
    v = s.Volume()
    good = valid and abs(v/ctrl.Volume()-1)<1e-6 and max(gaps)<1e-5
    return dict(**row,status="accepted" if good else "incorrect",valid=valid,volume=v,gaps=gaps)


def main(n):
    rows = []
    path = Path(f"target/occt_inner/tabs{n}.step")
    for a,b in ((12.,26.),(26.,12.),(18.,20.)):
        for angle in [0.,37.]:
            for depth in (2.,7.):
                for op in ("union","difference","intersection"):
                    r = one(a,b,angle,op,depth,path)
                    rows.append(r)
                    print(a,b,angle,depth,op,r["status"],flush=True)
            (OUT/f"tabs{n}.json").write_text(json.dumps(dict(environment=environment(),rows=rows),
                                                       allow_nan=False,indent=2)+"\n")
    return all(t["status"]=="accepted" for t in rows)


if __name__=="__main__":
    raise SystemExit(int(not main(int(sys.argv[1]))))

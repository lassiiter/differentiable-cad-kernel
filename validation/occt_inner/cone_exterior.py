"""Compare an independently assembled perforated frustum to stock CSG."""
import json
import sys
from pathlib import Path

import cadquery as cq
import numpy as np

from arc_material import boundary
from cone_wall import OUT, reference
from fixture_summary import text
from models import environment, serialize
from operations import attempt


def inspect(a,b,w,join,file):
    cone = cq.Solid.makeCone(a,b,40.)
    tab = cq.Solid.makeBox(18.,2*w,6.,(12.,-w,17.))
    ctrl = cone.fuse(tab) if join else cone.cut(tab)
    exact = np.pi*(a*a+a*b+b*b)*40./3.-reference(a,b,w)[1]+(18.*2*w*6. if join else 0.)
    assert ctrl.isValid() and len(ctrl.Solids())==1 and abs(ctrl.Volume()/exact-1)<1e-7
    q, = cq.importers.importStep(str(file)).vals()
    valid = q.isValid() and len(q.Solids())==len(q.Shells())==1
    gaps = [boundary(x,y)["max_mm"] for x,y in ((q,ctrl),(ctrl,q))] if valid else []
    rel = q.Volume()/exact-1
    area = q.Area()/ctrl.Area()-1
    return dict(occt=ctrl.Volume(),exact=exact,valid=valid,volume=q.Volume(),rel=rel,area=area,
                gaps=gaps,ok=valid and abs(rel)<1e-7 and abs(area)<1e-7 and max(gaps)<1e-6)


def main(n):
    rows = []
    for line in text(f"exterior{n}.log").splitlines():
        i,a,b,w,join,state,*mesh = line.split()
        file = Path(f"target/occt_inner/exterior{n}/{i}.step")
        r = dict(index=int(i),a=float(a),b=float(b),w=float(w),union=join=="true",log=line)
        if state=="written":
            r["step"] = attempt(lambda:inspect(r["a"],r["b"],r["w"],r["union"],file))
        if mesh[0]=="mesh" and "exact" in r["step"]:
            rel = float(mesh[-1])/r["step"]["exact"]-1
            r["mesh"] = dict(vertices=int(mesh[1]),triangles=int(mesh[2]),open=int(mesh[3]),
                             volume=float(mesh[4]),rel=rel,ok=int(mesh[3])==0 and abs(rel)<.001)
        r["ok"] = all(r.get(k,{}).get("ok",False) for k in ("step","mesh"))
        print(i,r.get("step",{}).get("ok"),r.get("step",{}).get("exception"),
              r.get("mesh",{}).get("open"),r.get("mesh",{}).get("rel"),flush=True)
        rows.append(r)
    data = dict(environment=environment(),rows=rows)
    (OUT/f"exterior{n}.json").write_text(json.dumps(data,allow_nan=False,default=serialize,
                                                   indent=2)+"\n")
    return len(rows)==12 and all(q["ok"] for q in rows)


if __name__=="__main__":
    raise SystemExit(int(not main(int(sys.argv[1]))))

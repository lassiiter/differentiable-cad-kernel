"""Four-parameter jar recovery from independently measured bulk properties."""
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np

from arc_material import boundary
from models import environment, exact, SCRATCH, serialize
from operations import attempt, mesh_check, step_check
from pocket_fit import solve_model, SCALE

STARTS = [[86.,29.,5.,10.],[132.,35.2,2.5,1.]]
BOUNDS = ([65.,24.,2.,.2],[155.,36.,6.,15.])
LIMITS = [.02,.02,.02,.02]


def ref(t):
    h,r,w,floor = map(float,t)
    s = cq.Workplane("XY").box(90,86,h-14,centered=(True,True,False)).val()
    s = s.fuse(cq.Solid.makeCylinder(r+w,16,(0,0,h-16)))
    s = s.cut(cq.Solid.makeCylinder(r,h,(0,0,floor)))
    assert s.isValid() and len(s.Solids())==len(s.Shells())==1
    return s


def build(t):
    m = solidgrad.Model()
    h,r,w,floor = [m.param(k,float(q)) for k,q in zip(["h","r","wall","floor"],t)]
    box = m.cube(90,86,h-14).translate(-45,-43,0)
    neck = m.cylinder(r+w,16).translate(0,0,h-16)
    return m.compile((box|neck)-m.cylinder(r,h).translate(0,0,floor))


def observe(t):
    s = ref(t)
    return np.r_[exact(s),s.Area()]


def solve(start,target,method,path):
    p = build(start) if method=="dcad" else None
    row = solve_model(p,start,target,observe,BOUNDS,192)
    if p is None:
        return row
    for key,edit in [("fit",np.ones(4)),("edit",np.array([1.1,.97,1.25,.6]))]:
        x = row["prediction"]*edit
        expected = ref(x)
        step = step_check(p,x,path,expected)
        mesh = mesh_check(p,x,expected)
        shape = cq.importers.importStep(str(path)).val()
        a,b = boundary(shape,expected),boundary(expected,shape)
        ok = step["ok"] and mesh["ok"] and max(a["max_mm"],b["max_mm"])<1e-6
        row[key] = dict(values=x,step=step,mesh=mesh,to_ref=a,to_native=b,ok=ok)
        row["ok"] &= ok
    return row


if __name__=="__main__":
    out = Path(sys.argv[1])
    hidden = np.array([105.,34.,3.,5.])
    target = observe(hidden)
    report = dict(environment=environment(),parameters=["height","inner","wall","floor"],
                  outputs=["volume","cx","cy","cz","xx","xy","xz","yy","yz","zz","area"],
                  starts=STARTS,bounds=BOUNDS,limits_mm=LIMITS,withheld=hidden,target=target,
                  scale=SCALE,segments=192,cases=[])
    for start in STARTS:
        for method in ["dcad","occt"]:
            row = attempt(lambda:solve(start,target,method,SCRATCH/f"{out.stem}.step"))
            row.update(start=start,method=method)
            if "prediction" in row:
                row["error"] = abs(row["prediction"]-hidden)
                row["ok"] &= bool((row["error"]<=LIMITS).all())
            print(start,method,row["ok"],row.get("prediction"),row.get("exception","")[:120],flush=True)
            report["cases"].append(row)
            out.write_text(json.dumps(report,indent=2,allow_nan=False,default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in report["cases"])))

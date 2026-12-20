"""Recover an interrupted rim from bulk measurements with no parameter penalty."""
import json
import math
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
from solidgrad.expr import sin, cos

from arc_material import boundary
from models import environment, exact, SCRATCH, serialize
from operations import attempt, mesh_check, step_check
from pocket_fit import solve_model, SCALE
from sector_bores import profile, ref

NAMES = ["outer","inner","height","sweep_deg","radius","inset_over_radius","bearing_deg"]
BOUNDS = ([10.,4.,9.,80.,.65,-.45,18.],[15.,8.,17.,165.,1.55,.65,63.])
STARTS = [[10.9,6.,11.,95.,1.35,-.1,30.],[13.3,7.6,16.,140.,.8,.55,55.]]
LIMITS = [.01,.01,.01,.05,.02,.02,.1]


def cartesian(x):
    a,b,h,angle,r,f,deg = x
    d = a-f*r
    phi = math.radians(deg)
    return [a,b,h,angle,r,d*math.cos(phi),d*math.sin(phi)]


def observe(t):
    s = ref("blind",cartesian(t))
    return np.r_[exact(s), s.Area()]


def program(start):
    m = solidgrad.Model()
    a,b,h,angle,r,f,deg = [m.param(k,v) for k,v in zip(NAMES,start)]
    d = a-f*r
    phi = deg*(math.pi/180.)
    stock = m.revolve(profile("blind",a,b,h),angle_deg=angle)
    tool = m.cylinder(r,18.).translate(d*cos(phi),d*sin(phi),5.)
    return m.compile(stock-tool)


def compare(p, x, path):
    expected = ref("blind",cartesian(x))
    step = step_check(p,x,path,expected)
    mesh = mesh_check(p,x,expected)
    actual = cq.importers.importStep(str(path)).val()
    a,b = boundary(actual,expected),boundary(expected,actual)
    return dict(x=x,step=step,mesh=mesh,to_ref=a,to_native=b,
                ok=step["ok"] and mesh["ok"] and max(a["max_mm"],b["max_mm"])<1e-6)


def solve(start,target,method,path):
    p = program(start) if method=="dcad" else None
    row = solve_model(p,start,target,observe,BOUNDS,192)
    if p is not None:
        for label,delta in [("fit",np.zeros(7)),("edit",np.array([.4,-.5,1.,17.,.15,-.15,-5.]))]:
            row[label] = attempt(lambda:compare(p,row["prediction"]+delta,path))
            row["ok"] &= row[label]["ok"]
    return row


if __name__ == "__main__":
    out = Path(sys.argv[1])
    withheld = np.array([12.2,6.7,13.6,112.5,1.1,.25,42.])
    target = observe(withheld)
    data = dict(environment=environment(), parameters=NAMES, segments=192,
                outputs=["volume","cx","cy","cz","xx","xy","xz","yy","yz","zz","area"],
                bounds=BOUNDS, starts=STARTS, limits=LIMITS, scale=SCALE,
                withheld=withheld, target=target, cases=[])
    for start in STARTS:
        for method in ["dcad","occt"]:
            row = attempt(lambda:solve(start,target,method,SCRATCH/f"{out.stem}.step"))
            row.update(method=method,start=start)
            if "prediction" in row:
                row["error"] = abs(row["prediction"]-withheld)
                row["ok"] &= bool((row["error"]<=LIMITS).all())
            print(method,row["ok"],row.get("prediction"),row.get("exception","")[:180],flush=True)
            data["cases"].append(row)
            out.write_text(json.dumps(data,indent=2,allow_nan=False,default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"])))

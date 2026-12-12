"""Recover a partial hollow taper from OCCT mass properties, then edit its angle."""
import json
from pathlib import Path
import sys

import numpy as np

from arc_material import boundary
from models import environment, exact, SCRATCH, serialize
from operations import attempt, mesh_check, step_check
from pocket_fit import solve_model, SCALE
from sectors import NAMES, make, ref

STARTS = [[6.,10.,13.,139.,-11.],[12.,16.,23.,289.,40.]]
BOUNDS = ([5.,9.,9.,95.,-45.],[13.,18.,28.,325.,65.])
LIMITS = [.008,.008,.008,.025,.025]


def observe(z):
    s = ref("cup",z)
    return np.r_[exact(s),s.Area()]


def solve(start,target,method,folder):
    p = make("cup",start,False) if method=="dcad" else None
    r = solve_model(p,start,target,observe,BOUNDS,192)
    if p is None:
        return r
    for label,mult in [("fit",np.ones(5)),("edit",np.array([.9,1.05,.85,.67,-1.]))]:
        z = r["prediction"]*mult
        s = ref("cup",z)
        path = folder/"fit.step"
        step = step_check(p,z,path,s)
        mesh = mesh_check(p,z,s)
        import cadquery as cq
        body = cq.importers.importStep(str(path)).val()
        a,b = boundary(body,s),boundary(s,body)
        ok = step["ok"] and mesh["ok"] and max(a["max_mm"],b["max_mm"]) < 1e-6
        r[label] = dict(x=z,step=step,mesh=mesh,to_ref=a,from_ref=b,ok=ok)
        r["ok"] &= ok
    return r


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    folder = SCRATCH/dest.stem
    folder.mkdir(exist_ok=True,parents=True)
    hidden = np.array([8.7,13.3,17.6,213.5,18.2])
    target = observe(hidden)
    data = dict(environment=environment(),parameters=NAMES,outputs=["volume","cx","cy","cz",
                "xx","xy","xz","yy","yz","zz","area"],scale=SCALE,segments=192,
                starts=STARTS,bounds=BOUNDS,limits=LIMITS,withheld=hidden,target=target,cases=[])
    for start in STARTS:
        for method in ["dcad","occt"]:
            r = attempt(lambda:solve(start,target,method,folder))
            r.update(start=start,method=method)
            if "prediction" in r:
                r["error"] = abs(r["prediction"]-hidden)
                r["ok"] &= bool((r["error"]<=LIMITS).all())
            print(start,method,r["ok"],r.get("prediction"),r.get("exception",""),flush=True)
            data["cases"].append(r)
            dest.write_text(json.dumps(data,indent=2,default=serialize,allow_nan=False)+"\n")
    raise SystemExit(int(not all(q["ok"] for q in data["cases"])))

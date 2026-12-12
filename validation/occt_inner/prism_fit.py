"""Five-parameter recovery of a bored block with a sheared circular tool."""
import json
from pathlib import Path
import sys

import cadquery as cq
import numpy as np

from models import SCRATCH, environment, exact, serialize
from operations import step_check, attempt
from panel_array import shell
from pocket_fit import solve_model
from prism_cut import KEYS, make, size
from oblique import reference

# Stay inside the known through or blind topology throughout each fit.
COMMON = [[3.,-8.,11.,.8],[8.,8.,15.,3.5]]
WIDTH = {"blind":[16.,23.],"hole":[4.,7.]}
STARTS = [[4.,-5.,11.4,3.1],[7.4,6.,14.8,1.1]]
SCALE = np.array([20000.,.25,.25,10.,200.,1.,2.,150.,2.,20.,6000.])
LIMIT = .05
N = 384


def observe(key,x):
    body = make(key,x,False)
    return np.r_[exact(body),body.Area()]


def components(key,x):
    # Rebuild stock and the removed section in OCCT on every call.
    # Translate the two central moments to the common material centroid.
    r,dx,h,z,t = x
    w,d = size(key)
    box = cq.Solid.makeBox(w,d,t,(-w/2,-d/2,z))
    fraction = min(h-z,t)/h
    tool = reference("disk",[dx*fraction,3*fraction,h*fraction,0.,r,0.,0.])
    removed = tool.translate((dx*z/h,3*z/h,z))
    a,b = exact(box),exact(removed)
    volume = a[0]-b[0]
    center = (a[0]*a[1:4]-b[0]*b[1:4])/volume

    def shifted(q):
        u = q[1:4]-center
        return q[0]*(q[4:]+np.outer(u,u)[np.triu_indices(3)])

    cov = (shifted(a)-shifted(b))/volume
    caps = [f for f in removed.Faces() if f.geomType()=="PLANE"]
    assert len(caps)==2
    area = box.Area()+removed.Area()-sum(f.Area() for f in caps)*(2 if key=="hole" else 1)
    return np.r_[volume,center,cov,area]


def fit(key,start,bounds,target,n,path):
    p = make(key,start,True) if n else None
    row = solve_model(p,start,target,lambda z:components(key,z),bounds,n,scale=SCALE)
    z = row["prediction"]
    row.update(occt_at_prediction=observe(key,z))
    if n:
        ref = make(key,z,False)
        row.update(step=step_check(p,z,path,ref),shell=shell(ref,path))
        row["ok"] &= row["step"]["ok"] and row["shell"]["ok"]
    return row


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    data = dict(environment=environment(),parameters=KEYS,scale=SCALE,limit_mm=LIMIT,cases=[])
    for key,withheld in (("blind",[5.7,3.1,13.8,2.2,19.4]),("hole",[6.4,-2.7,12.8,2.6,5.7])):
        target = observe(key,withheld)
        control = components(key,withheld)
        assert max(abs(target-control)/SCALE)<1e-6
        bounds = [a+[b] for a,b in zip(COMMON,WIDTH[key])]
        for prefix,t in zip(STARTS,WIDTH[key]):
            start = prefix+[t]
            for n in (N,0):
                row = attempt(lambda:fit(key,start,bounds,target,n,SCRATCH/f"{dest.stem}_{key}.step"))
                row.update(key=key,segments=n,start=start,bounds=bounds,withheld=withheld,
                           target=target,occt_components=control)
                if "prediction" in row:
                    row["abs_mm"] = abs(row["prediction"]-withheld)
                    row["ok"] &= max(row["abs_mm"])<LIMIT
                data["cases"].append(row)
                print(key,n,row["ok"],row.get("nfev"),row.get("abs_mm",row.get("exception","")))
                dest.write_text(json.dumps(data,indent=2,default=serialize,allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"])))

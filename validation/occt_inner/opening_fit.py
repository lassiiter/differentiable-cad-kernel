"""Six free parameters recovered from independent OCCT solid integrals."""
import json
from pathlib import Path
import sys

import numpy as np

from models import environment, exact, serialize
from openings import NAMES, compare, program, reference
from operations import attempt
from pocket_fit import SCALE, solve_model

BOUNDS = ([9.,7.,6.,-10.,-5.,.4],[18.,15.,12.,9.,5.,2.3])
STARTS = [[10.,8.,10.,5.,-3.,.7],[16.,14.,6.5,-9.,4.5,2.1]]
LIMITS = np.array([.005,.04,.04,.02,.02,.02])
N = 192


def observe(x):
    solid = reference("rectangle",x)
    return np.r_[exact(solid),solid.Area()]


def fit(method,start,target):
    p = program(method,start) if method!="occt" else None
    row = solve_model(p,start,target,observe,BOUNDS,N)
    if p is not None:
        x = row["prediction"]
        for key,t in [("fit",x),("edit",x*[.9,.8,1.15,-1.,-.9,1.1])]:
            geometry = compare(method,t,"fillet",p=p)
            geometry.update(x=t)
            row[key] = geometry
            row["ok"] &= geometry["ok"]
    return row


if __name__=="__main__":
    out = Path(sys.argv[1])
    withheld = np.array([13.5,11.,7.5,-4.3,1.2,1.2])
    target = observe(withheld)
    data = dict(environment=environment(),segments=N,validation_mesh_segments=128,
                parameters=NAMES, outputs=["volume","cx","cy","cz","xx","xy","xz","yy","yz","zz","area"],
                withheld=withheld,target=target,starts=STARTS,bounds=BOUNDS,limits_mm=LIMITS,
                scales=SCALE,results=[])
    for start in STARTS:
        for method in ["rectangle","boolean","occt"]:
            row = attempt(lambda:fit(method,start,target))
            row.update(method=method,start=start)
            if "prediction" in row:
                row["error_mm"] = abs(row["prediction"]-withheld)
                row["ok"] &= bool((row["error_mm"]<=LIMITS).all())
            print(method,start,row["ok"],row.get("prediction"),row.get("exception",""),flush=True)
            data["results"].append(row)
            out.write_text(json.dumps(data,indent=2,default=serialize,allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["results"])))

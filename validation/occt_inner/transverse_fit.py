"""Recover independent face slopes and five lengths from OCCT mass properties."""
import json
from pathlib import Path
import sys

import numpy as np

from models import SCRATCH, environment, exact, serialize
from operations import attempt, step_check
from panel_array import shell
from pocket_fit import solve_model
from transverse import KEYS, make

# For |slope| <= .21 and |x| <= 20 the block stays positive in
# thickness. The selected lower bounds keep the tool off the cap edges.
LO = [4.,-6.,21.,4.,9.,-.21,-.21]
HI = [7.,6.,25.,6.,11.,.21,.21]
STARTS = [[4.6,-4.,21.3,4.4,9.2,-.13,.16],[6.8,5.,24.5,5.9,10.8,.18,-.16]]
TARGETS = [[5.4,2.9,23.,5.2,9.9,.12,-.09],[6.1,-2.3,22.5,4.8,10.4,0.,0.]]
SCALE = np.array([12000.,.4,.4,10.,150.,1.,20.,100.,1.,20.,5000.])
LIMIT = np.array([.05]*5+[.001]*2)
N = 384


def observe(z):
    s = make("hole",z,False)
    return np.r_[exact(s),s.Area()]


def fit(start,target,segments,path):
    model = make("hole",start,True) if segments else None
    row = solve_model(model,start,target,observe,[LO,HI],segments,scale=SCALE)
    z = row["prediction"]
    row.update(occt_at_prediction=observe(z))
    if segments:
        ref = make("hole",z,False)
        row.update(step=step_check(model,z,path,ref),shell=shell(ref,path))
        row["ok"] &= row["step"]["ok"] and row["shell"]["ok"]
    return row


if __name__=="__main__":
    dest = Path(sys.argv[1])
    data = dict(environment=environment(),parameters=KEYS,bounds=[LO,HI],scale=SCALE,limits=LIMIT,cases=[])
    for withheld in TARGETS:
        target = observe(withheld)
        for start in STARTS:
            for n in (N,0):
                row = attempt(lambda:fit(start,target,n,SCRATCH/f"{dest.stem}.step"))
                row.update(start=start,segments=n,target=target,withheld=withheld)
                if "prediction" in row:
                    row["abs_error"] = abs(row["prediction"]-withheld)
                    row["ok"] &= np.all(row["abs_error"]<LIMIT)
                data["cases"].append(row)
                print(n,row["ok"],row.get("nfev"),row.get("abs_error",row.get("exception","")))
                dest.write_text(json.dumps(data,indent=2,default=serialize,allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"])))

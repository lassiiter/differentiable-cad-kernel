"""Fit seven dimensions of a through hole after a prior transverse trim."""
import json
from pathlib import Path
import sys

import numpy as np

from models import SCRATCH, environment, exact, serialize
from operations import attempt, step_check
from panel_array import shell
from pocket_fit import solve_model
from recut import KEYS, make
from transverse_fit import SCALE, LIMIT, N

# The second stock has positive thickness even at the extreme slopes.
# Each tool lies in |x| <= 13 so the first cut always extends beyond it.
LO = [4.,-6.,21.,7.3,5.,-.11,-.11]
HI = [7.,6.,25.,8.3,6.3,.11,.11]
STARTS = [[4.6,-4.,21.3,7.5,5.2,-.09,.08],[6.8,5.,24.5,8.2,6.1,.09,-.09]]
TARGETS = [[5.4,2.9,23.,7.9,5.8,.06,-.07],[6.1,-2.3,22.5,7.8,5.6,0.,0.]]


def observe(z):
    s = make("through",z,False)
    return np.r_[exact(s),s.Area()]


def fit(start,target,segments,path):
    model = make("through",start,True) if segments else None
    row = solve_model(model,start,target,observe,[LO,HI],segments,scale=SCALE)
    z = row["prediction"]
    row.update(occt_at_prediction=observe(z))
    if segments:
        ref = make("through",z,False)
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

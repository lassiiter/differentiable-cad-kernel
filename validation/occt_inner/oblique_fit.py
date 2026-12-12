"""Identify a tilted, eccentrically drilled rounded plate from mass and area."""
import json
from pathlib import Path
import sys

import numpy as np

from models import SCRATCH, environment, exact, serialize
from oblique import CASES, KEYS, build, reference, shell
from operations import attempt, step_check
from pocket_fit import solve_model

# Same search region and starting vectors for every observed solid.
BOUNDS = [[-9.,-9.,7.,2.,3.,-7.,-6.],[9.,9.,18.,8.,7.,7.,6.]]
STARTS = [[-3.,6.,9.,3.,4.,-4.,3.],[7.,-5.,16.,7.,6.7,6.,-4.]]
SCALE = np.array([15000.,4.,4.,10.,140.,5.,15.,80.,15.,25.,4200.])
LIMIT = .05


def observe(x):
    s = reference("both",x)
    return np.r_[exact(s),s.Area()]


def fit(start, target, n, path):
    model = build("both",start) if n else None
    row = solve_model(model,start,target,observe,BOUNDS,n,scale=SCALE)
    prediction = row["prediction"]
    row.update(occt_at_solution=observe(prediction))
    if model is not None:
        for label,sign in (("fit",1),("reflected_lean",-1)):
            changed = prediction.copy()
            changed[:2] *= sign
            ref = reference("both",changed)
            export = step_check(model,changed,path,ref)
            geometry = shell(ref,path)
            row[label] = dict(x=changed,step=export,shell=geometry)
            row["ok"] &= export["ok"] and geometry["ok"]
    return row


if __name__ == "__main__":
    out,n = Path(sys.argv[1]),int(sys.argv[2])
    if sys.argv[3:] == ["planar"]:
        # Normalize the in-plane cross covariance like a correlation:
        # geometric mean of the two fixed in-plane variance scales.
        SCALE[5] = np.sqrt(SCALE[4]*SCALE[7])
    else:
        assert not sys.argv[3:]
    data = dict(environment=environment(),keys=KEYS,starts=STARTS,bounds=BOUNDS,
                scale=SCALE,limit_mm=LIMIT,method="dcad" if n else "occt",segments=n,cases=[])
    for key in ("both_lean","both_axial"):
        withheld = np.array(CASES[key][1])
        target = observe(withheld)
        for start in STARTS:
            row = attempt(lambda: fit(start,target,n,SCRATCH/f"{out.stem}.step"))
            row.update(key=key,start=start,withheld=withheld,target=target)
            if "prediction" in row:
                row.update(error_mm=abs(row["prediction"]-withheld))
                row["ok"] &= max(row["error_mm"]) < LIMIT
            data["cases"].append(row)
            print(key,n,row["ok"],row.get("nfev"),row.get("error_mm",row.get("exception","")[:240]))
            out.write_text(json.dumps(data,indent=2,allow_nan=False,default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"])))

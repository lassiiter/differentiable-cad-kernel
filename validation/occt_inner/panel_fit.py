"""Identical eleven measurements and independent starts for two array topologies."""
from pathlib import Path
import json
import sys

import numpy as np
import torch

from models import SCRATCH, environment, exact, serialize
from operations import attempt, step_check
from panel_array import KEYS, build, reference, shell
from pocket_fit import solve_model

N = 320
SCALE = np.array([30000.,50.,50.,10.,1800.,1800.,100.,1800.,100.,25.,9000.])
# The fifth parameter means angle (degrees) or x stretch (dimensionless).
TASKS = {
    "radial": dict(bounds=[[-9.,8.,3.,54.,266.],[9.,18.,8.,85.,365.]],
                   starts=[[-5.,9.,4.,57.,285.],[7.,16.,7.5,79.,351.]],
                   withheld=[2.8,13.4,5.6,68.5,322.5],limits=[.05]*5),
    "after_scale": dict(bounds=[[-9.,8.,3.,54.,.95],[9.,18.,8.,85.,1.45]],
                        starts=[[-5.,9.,4.,57.,1.],[7.,16.,7.5,79.,1.36]],
                        withheld=[-2.4,11.7,6.3,62.1,1.15],limits=[.05]*4+[.001])
}


def expand(kind,z):
    # Insert only the unused parameter, absent from the active graph.
    return np.insert(z,5,1.) if kind=="radial" else np.insert(z,4,360.)


def fit(kind,start,target,n,path):
    def observe(z):
        s = reference(kind,expand(kind,z))
        return np.r_[exact(s),s.Area()]

    p = None
    if n:
        program = build(kind,expand(kind,start))

        def p(t,**kwargs):
            unused = t.new_tensor([1. if kind=="radial" else 360.])
            z = torch.cat([t,unused] if kind=="radial" else [t[:4],unused,t[4:]])
            return program(z,**kwargs)

    row = solve_model(p,start,target,observe,TASKS[kind]["bounds"],n,scale=SCALE)
    z = row["prediction"]
    row.update(occt_at_solution=observe(z))
    if n:
        x = expand(kind,z)
        ref = reference(kind,x)
        row.update(step=step_check(program,x,path,ref),shell=shell(ref,path))
        row["ok"] &= row["step"]["ok"] and row["shell"]["ok"]
    return row


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    data = dict(environment=environment(),scale=SCALE,tasks=TASKS,cases=[])
    for kind,task in TASKS.items():
        task["parameters"] = KEYS[:4]+[KEYS[4 if kind=="radial" else 5]]
        s = reference(kind,expand(kind,task["withheld"]))
        target = np.r_[exact(s),s.Area()]
        for start in task["starts"]:
            for n in (N,0):
                row = attempt(lambda:fit(kind,start,target,n,SCRATCH/f"{dest.stem}_{kind}.step"))
                row.update(kind=kind,start=start,segments=n,target=target)
                if "prediction" in row:
                    err = abs(row["prediction"]-task["withheld"])
                    row.update(abs_error=err)
                    row["ok"] &= np.all(err < task["limits"])
                print(kind,n,row["ok"],row.get("nfev"),row.get("abs_error",row.get("exception","")))
                data["cases"].append(row)
                dest.write_text(json.dumps(data,indent=2,allow_nan=False,default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"])))

"""Separate OCCT Boolean differencing from frozen replay's local radius."""
import json
from pathlib import Path
import sys

import numpy as np

from models import environment, serialize
from prism_cut import CASES, KEYS, LIMIT, SCALE, make


def observe(key,z):
    ref = make(key,z,False)
    return np.r_[ref.Volume(),ref.Area(),ref.Center().toTuple()]


def compare(key,x,row):
    assert row["ok"] and row["x"]==x.tolist()
    jac,expected = np.array(row["jac"]),np.array(row["expected"])
    probes = []
    for h in (.01,.005):
        for i,d in enumerate(h*np.eye(len(x))):
            lo,hi = observe(key,x-d),observe(key,x+d)
            fd = (hi-lo)/(2*h)
            mesh = abs(fd-jac[:,i])/np.maximum(abs(fd),SCALE)
            smooth = abs(fd-expected[:,i])/np.maximum(abs(expected[:,i]),SCALE)
            probes.append(dict(h=h,i=i,minus=lo,plus=hi,fd=fd,mesh=mesh,formula=smooth,
                               ok=max(mesh)<LIMIT["occt"],reference_ok=max(smooth)<LIMIT["occt_fd"]))
    return dict(x=x,jac=jac,expected=expected,probes=probes,ok=all(q["ok"] for q in probes),
                reference_ok=all(q["reference_ok"] for q in probes))


if __name__ == "__main__":
    src,dest = map(Path,sys.argv[1:])
    source = json.loads(src.read_text())
    data = dict(environment=environment(),keys=KEYS,source=src.name,limits=LIMIT,scale=SCALE,cases={})
    assert data["environment"]==source["environment"] and source["mode"]=="composite"
    for key,x in CASES.items():
        row = compare(key,np.array(x),source["cases"][key])
        print(key,row["ok"],row["reference_ok"],max(max(q["mesh"]) for q in row["probes"]))
        data["cases"][key] = row
        dest.write_text(json.dumps(data,indent=2,default=serialize,allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] and r["reference_ok"] for r in data["cases"].values())))

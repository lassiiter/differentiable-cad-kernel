"""Audit both sides of cap, wall and diagonal polygon contact."""
import json
from math import sqrt
from pathlib import Path
import sys

import numpy as np

from models import SCRATCH, environment, serialize
from openings import compare, program, reference, X
from operations import attempt, mesh_check, step_check


def trial(name, margin):
    x = X.copy()
    kind = "pair" if name in ("pair","diagonal") else "rectangle"
    if name=="diagonal":
        d = (4+margin)/sqrt(2)-2
        x[3:5] = [1-d, 8+d]
    elif name=="pair":
        x[3] = -1-margin
    elif name=="outer":
        x[3] = -17+margin
    elif name=="height":
        x[0] = 2+margin
    if margin>0:
        row = attempt(lambda:compare(kind,x,"fillet"))
    else:
        try:
            ref = reference(kind,x)
            occt = dict(ok=True,volume=ref.Volume())
        except Exception as exc:
            ref = reference(kind,x,False)
            occt = dict(ok=False,exception=repr(exc))
        p = program(kind,x)
        row = dict(occt=occt,mesh=attempt(lambda:mesh_check(p,x,ref)),
                   step=attempt(lambda:step_check(p,x,SCRATCH/"opening_limits.step",ref)))
        reason = "half its thinnest extent" if name=="height" else "insufficient clearance around polygonal openings"
        row["ok"] = not occt["ok"] and all(
            reason in row[k].get("exception","") for k in ["mesh","step"])
        if "--old-check" in sys.argv[2:]:
            row["ok"] = not occt["ok"] and all(
                "clearance" in row[k].get("exception","") or "does not fit" in row[k].get("exception","")
                for k in ["mesh","step"])
    row.update(name=name,kind=kind,margin=margin,x=x)
    return row


if __name__=="__main__":
    dest=Path(sys.argv[1])
    data=dict(environment=environment(),segments=128,cases=[])
    for name in ["height","outer","pair","diagonal"]:
        for margin in [.1,0.,-.1]:
            row = trial(name,margin)
            data["cases"].append(row)
            print(name,margin,row["ok"],row.get("occt",{}).get("ok"),
                  row.get("exception",row.get("step",{}).get("exception","")),flush=True)
            dest.write_text(json.dumps(data,indent=2,default=serialize,allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"])))

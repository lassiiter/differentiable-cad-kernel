"""Pointwise material derivative comparisons on posed bores and open cuts."""
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np

from arc_material import boundary
from corner_sets import OUT, reference, topology
from models import environment, serialize
from operations import attempt
from trim_fields import check_model, LIMIT, SEED

NAMES = ["height", "radius", "yaw", "dx"]


def check(dims, path):
    w,d,h,r,x,y,z,length = dims
    args = [h,r,-42.,7.]
    m = solidgrad.Model()
    high, radius, yaw, dx = [m.param(k,v) for k,v in zip(NAMES,args)]
    tool = m.cylinder(radius, high+length-h, segments=32).translate(x,y,high/2 if z>0 else z)
    p = m.compile((m.cube(w,d,high)-tool).rotate(11.,23.,yaw).translate(dx,-5.,4.))
    result = attempt(lambda: check_model(dict(x=args),384,"roundoff",p,NAMES))
    result["args"] = args

    def geometry():
        ctrl = reference(dims,args[:2])
        for axis, angle in zip(np.eye(3)[::-1], [args[2],23.,11.]):
            ctrl = ctrl.rotate((0,0,0),tuple(axis),angle)
        ctrl = ctrl.translate((args[3],-5.,4.))
        assert ctrl.isValid() and len(ctrl.Solids())==1
        p.export_step(args,path)
        s, = cq.importers.importStep(str(path)).vals()
        valid = s.isValid() and len(s.Solids())==len(s.Shells())==1
        rel = s.Volume()/ctrl.Volume()-1
        gaps = [boundary(a,b)["max_mm"] for a,b in ((s,ctrl),(ctrl,s))]
        return dict(valid=valid, rel=rel, gaps=gaps, ok=valid and abs(rel)<1e-9 and max(gaps)<1e-6)

    result["step"] = attempt(geometry)
    result["ok"] &= result["step"]["ok"]
    return result


def main(n):
    rows = []
    for i,row in enumerate(topology(n)[:24]):
        if i%3 == 1:
            continue
        trial = attempt(lambda: check(row["x"],Path(f"target/occt_inner/posed_cut{n}.step")))
        trial.update(dims=row["x"], index=i)
        rows.append(trial)
        print(i, trial["ok"], trial.get("step",{}).get("ok"),
              trial.get("exception","")[:80], [p["parameter"] for p in trial.get("probes",[])
                                               if not p["ok"]], flush=True)
        data = dict(environment=environment(), limit=LIMIT, seed=SEED, segments=384,
                    fields=["positions","split_normals"],rows=rows)
        (OUT/f"posed_cut{n}.json").write_text(json.dumps(data,indent=2,allow_nan=False,
                                                         default=serialize)+"\n")
    return len(rows)==16 and all(r["ok"] for r in rows)


if __name__=="__main__":
    raise SystemExit(int(not main(int(sys.argv[1]))))

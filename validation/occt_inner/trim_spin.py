"""Differentiate a tool spin, output transform and coupled parameter separately."""
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np

from arc_material import boundary
from corner_sets import OUT
from models import environment, serialize
from operations import attempt
from trim_fields import check_model, LIMIT, SEED


def check(center, blind, angle, count, path):
    x = [angle, -37., 0., 7.5 if blind else -2.]
    names = ["tool", "pose", "shared", "start"]
    m = solidgrad.Model()
    tool, pose, shared, start = [m.param(k, v) for k,v in zip(names,x)]
    offset = 10. if center else 0.
    cutter = (m.cylinder(4.,24.,segments=32).rotate(0.,0.,tool+shared)
              .translate(offset,offset,start))
    b = m.cube(20.,20.,20.)-cutter
    p = m.compile(b.rotate(11.,23.,pose-2*shared).translate(7.,-5.,4.))
    result = attempt(lambda: check_model(dict(x=x), count, "roundoff", p, names))
    result["x"] = x
    ctrl = cq.Solid.makeBox(20.,20.,20.).cut(cq.Solid.makeCylinder(4.,24.,(offset,offset,x[3])))
    for axis, a in zip(np.eye(3)[::-1], [x[1],23.,11.]):
        ctrl = ctrl.rotate((0,0,0),tuple(axis),a)
    ctrl = ctrl.translate((7.,-5.,4.))
    assert ctrl.isValid() and len(ctrl.Solids())==1
    p.export_step(x,path)
    s, = cq.importers.importStep(str(path)).vals()
    valid = s.isValid() and len(s.Solids())==len(s.Shells())==1
    rel = s.Volume()/ctrl.Volume()-1
    gaps = [boundary(a,b)["max_mm"] for a,b in ((s,ctrl),(ctrl,s))]
    result["step"] = dict(valid=valid, rel=rel, gaps=gaps,
                          ok=valid and abs(rel)<1e-9 and max(gaps)<1e-6)
    result["ok"] &= result["step"]["ok"]
    return result


def main(n):
    rows = []
    for center in (False,True):
        for blind in (False,True):
            for angle in (12., -28.):
                for count in (96,384):
                    row = attempt(lambda: check(center,blind,angle,count,
                                                Path(f"target/occt_inner/spin{n}.step")))
                    row.update(center=center, blind=blind, angle=angle, segments=count)
                    rows.append(row)
                    print(center,blind,angle,count,row["ok"],row.get("exception","")[:80],
                          [p["parameter"] for p in row.get("probes",[]) if not p["ok"]],flush=True)
                    data = dict(environment=environment(),limit=LIMIT,seed=SEED,
                                fields=["positions","split_normals"],rows=rows)
                    (OUT/f"spin{n}.json").write_text(json.dumps(data,indent=2,allow_nan=False,
                                                               default=serialize)+"\n")
    return len(rows)==16 and all(r["ok"] for r in rows)


if __name__=="__main__":
    raise SystemExit(int(not main(int(sys.argv[1]))))

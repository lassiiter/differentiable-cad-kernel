"""Rigidly move each operand before intersection, or move the result."""
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np

from arc_material import boundary
from cone_tabs import OUT
from models import environment, serialize
from operations import attempt
from trim_fields import check_model, LIMIT, SEED


def case(a,b,side,before,path):
    t = [a,b,side,31.,-19.,43.,6.]
    names = ["lower","upper","side","rx","ry","rz","offset"]
    m = solidgrad.Model()
    l,u,v,rx,ry,rz,offset = [m.param(k,x) for k,x in zip(names,t)]
    cone = m.cone(l,u,49.,segments=128)
    tab = m.cube(25.,6.,11.).translate(10.,v,18.)
    def move(s):
        return s.rotate(rx,ry,rz).translate(offset,-5.,9.)
    result = move(cone).intersection(move(tab)) if before else move(cone.intersection(tab))
    p = m.compile(result)
    s = cq.Solid.makeCone(a,b,49.).intersect(cq.Solid.makeBox(25.,6.,11.,(10.,side,18.)))
    for axis,angle in zip(np.eye(3)[::-1],t[3:6][::-1]):
        s = s.rotate((0,0,0),tuple(axis),angle)
    s = s.translate((t[6],-5.,9.))
    assert s.isValid() and len(s.Solids())==1
    def step():
        p.export_step(t,path)
        q, = cq.importers.importStep(str(path)).vals()
        valid = q.isValid() and len(q.Solids())==len(q.Shells())==1
        gap = [boundary(c,d)["max_mm"] for c,d in ((q,s),(s,q))]
        rel = q.Volume()/s.Volume()-1
        return dict(valid=valid,volume=q.Volume(),ref=s.Volume(),rel=rel,gap=gap,
                    ok=valid and max(gap)<1e-6 and abs(rel)<1e-7)
    exchange = attempt(step)
    probe = attempt(lambda: check_model(dict(x=t),192,"roundoff",p,names))
    return dict(values=t,names=names,step=exchange,fields=probe,ok=exchange["ok"] and probe["ok"])


def main(n):
    rows = []
    for a,b in [(13.,29.),(29.,13.)]:
        for side in (-8.,-2.,3.):
            for before in (True,False):
                r = attempt(lambda:case(a,b,side,before,Path(f"target/occt_inner/pose_block{n}.step")))
                r.update(a=a,b=b,side=side,before=before)
                print(a,b,side,before,r["ok"],r.get("exception"),r.get("step",{}).get("exception"),
                      r.get("fields",{}).get("exception"),flush=True)
                rows.append(r)
                data = dict(environment=environment(),limit=LIMIT,seed=SEED,rows=rows)
                (OUT/f"pose_block{n}.json").write_text(json.dumps(data,allow_nan=False,
                    default=serialize,indent=2)+"\n")
    return len(rows)==12 and all(q["ok"] for q in rows)


if __name__=="__main__":
    raise SystemExit(int(not main(int(sys.argv[1]))))

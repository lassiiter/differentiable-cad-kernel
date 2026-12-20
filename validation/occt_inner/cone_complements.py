"""Both subtraction orders, union and intersection share one set of controls."""
import json
import sys
from pathlib import Path

import cadquery as cq
import solidgrad
import numpy as np

from arc_material import boundary
from cone_block import NAMES, STEPS, OUT, control, mesh
from models import environment, serialize
from operations import attempt
from trim_fields import check_model, LIMIT, SEED

OPS = ("intersection","pocket","outside","union")


def compile_op(x,op,segments=64):
    m = solidgrad.Model()
    a,b,h,u,v,w,d,k,r,s = [m.param(name,z) for name,z in zip(NAMES,x)]
    c = m.cone(a,b,h,segments=segments).rotate(0.,0.,s)
    t = m.cube(23.,d,k).translate(u,v,w).rotate(0.,0.,r)
    return m.compile(dict(intersection=c.intersection(t),pocket=c-t,outside=t-c,union=c.union(t))[op])


def controls(x):
    a,b,h,u,v,w,d,k,r,_ = x
    c = cq.Solid.makeCone(a,b,h)
    t = cq.Solid.makeBox(23.,d,k,(u,v,w)).rotate((0,0,0),(0,0,1),r)
    common,cut = control(x)
    stock = np.pi*h*(a*a+a*b+b*b)/3.
    block = 23.*d*k
    refs = [common,c.cut(t),t.cut(c),c.fuse(t)]
    expected = [cut,stock-cut,block-cut,stock+block-cut]
    values = np.array([[q.Volume(),e] for q,e in zip(refs,expected)])
    assert all(q.isValid() and len(q.Solids())==1 for q in refs)
    assert max(abs(values[:,0]/values[:,1]-1))<1e-7
    return refs,values


def step(p,x,path,s,expected):
    p.export_step(x.tolist(),path)
    q, = cq.importers.importStep(str(path)).vals()
    valid = q.isValid() and len(q.Solids())==len(q.Shells())==1
    gaps = [boundary(a,b)["max_mm"] for a,b in ((s,q),(q,s))] if valid else []
    area = q.Area()/s.Area()-1
    rel = q.Volume()/expected-1
    return dict(volume=q.Volume(),occt=s.Volume(),integral=expected,area_rel=area,
                valid=valid,gaps=gaps,rel=rel,ok=valid and max(gaps)<1e-6 and abs(rel)<1e-7
                and abs(area)<1e-7)


def suite(x,n):
    refs,values = controls(x)
    gradients = [[] for _ in OPS]
    for h in STEPS:
        pairs = np.array([[controls(x+sign*e)[1] for sign in (1,-1)] for e in np.eye(len(x))*h])
        for i,g in enumerate(gradients):
            y = pairs[:,:,i,:]
            jac = (y[:,0]-y[:,1])/(2*h)
            err = max(abs(jac[:,0]-jac[:,1])/np.maximum(abs(jac[:,1]),1.))
            g.append(dict(step=h,jac=jac,volumes=y,error=err))
    for i,op in enumerate(OPS):
        p = compile_op(x,op)
        s = attempt(lambda:step(p,x,Path(f"target/occt_inner/comb{n}.step"),refs[i],values[i,1]))
        ctrl = dict(integral=values[i,1],gradient=gradients[i])
        for count in (96,384):
            body = attempt(lambda:mesh(x,p,count,ctrl))
            field = attempt(lambda:check_model(dict(x=x),count,"roundoff",p,NAMES,steps=STEPS))
            ok = s["ok"] and body["ok"] and field["ok"] and max(g["error"] for g in gradients[i])<1e-4
            print(x[0],op,count,s["ok"],body.get("worst",body.get("exception")),
                  field.get("exception",[q["parameter"] for q in field.get("probes",[]) if not q["ok"]]),
                  flush=True)
            yield dict(x=x,op=op,count=count,step=s,reference=ctrl,mesh=body,fields=field,ok=ok)


def main(n):
    rows = []
    for a,b,v,r in [(12.,26.,-4.,0.),(26.,12.,1.,29.),(18.,20.,-6.,-21.)]:
        x = np.array([a,b,40.,12.,v,17.,8.,6.,r,-17.])
        for q in suite(x,n):
            rows.append(q)
            data = dict(environment=environment(),names=NAMES,steps=STEPS,limit=LIMIT,seed=SEED,
                        columns=["fresh","replay","OCCT","integral"],rows=rows)
            (OUT/f"comb{n}.json").write_text(json.dumps(data,allow_nan=False,default=serialize,
                                                        indent=2)+"\n")
    return len(rows)==24 and all(q["ok"] for q in rows)


if __name__=="__main__":
    raise SystemExit(int(not main(int(sys.argv[1]))))

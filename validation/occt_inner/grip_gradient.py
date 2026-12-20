"""Independently vary the taper, grip placement and object pose."""
import json
import sys
from pathlib import Path

import solidgrad
import cadquery as cq
import numpy as np
import torch

from handle_union import CASES, shape
from models import environment,serialize
from operations import attempt
from trim_fields import check_model
from cone_resolution import volume

NAMES="base rim height x y z yaw".split()
STEPS=(1e-4,5e-5)
OUT=Path("docs/results/occt_inner/fixtures")


def compile_op(x,points,reverse=False):
    m=solidgrad.Model()
    a,b,h,u,v,w,yaw=[m.param(k,p) for k,p in zip(NAMES,x)]
    cup=m.revolve([(0,0),(a,0),(b,h),(b-3,h),(a-3,4),(0,4)])
    grip=m.extrude(points,(0,-10,0),origin=(0,5,0),x_dir=(1,0,0),y_dir=(0,0,1))
    grip=grip.translate(u,v,w)
    both=grip.union(cup) if reverse else cup.union(grip)
    return m.compile(both.rotate(0.,0.,yaw))


def control(x,points):
    a,b,h,u,v,w,yaw=x
    cup=cq.Solid.makeCone(a,b,h).cut(cq.Solid.makeCone(a-3,b-3,h-4,(0,0,4)))
    arm=cq.Workplane("XZ",origin=(u,5+v,w)).polyline(points).close().extrude(10).val()
    ref=cup.fuse(arm).rotate((0,0,0),(0,0,1),yaw)
    assert ref.isValid() and len(ref.Solids())==len(ref.Shells())==1
    return ref.Volume()


def test(model,x,count,reference):
    def fresh(t):
        return model(t,circle_segments=count,height_segments=2,mesh_dtype=torch.float64,retain_handle=True)
    t=torch.tensor(x,requires_grad=True)
    v,f,meta=fresh(t)
    faces=f.numpy()
    edges=np.concatenate([faces[:,[i,(i+1)%3]] for i in range(3)])
    reps=np.unique(np.sort(edges,axis=1),axis=0,return_counts=True)[1]
    closed=(np.all(reps==2) and len(v)-len(reps)+len(f)==0 and
            set(map(tuple,edges))==set(map(tuple,edges[:,::-1])))
    val=volume(v,f)
    rel=val.item()/reference["volume"]-1
    g,=torch.autograd.grad(val,t)
    grad=g.numpy()
    probes=[]
    for h,ctrl in zip(STEPS,reference["checks"]):
        samples=[]
        for d in np.eye(len(x))*h:
            both=[]
            for sign in (1,-1):
                z=x+sign*d
                q,i,_=fresh(torch.tensor(z))
                raw=meta.handle.evaluate_frozen_f64_bytes(z.tolist())
                replay=torch.tensor(np.frombuffer(raw,np.float64).reshape(-1,3))
                both.append([volume(q,i).item(),volume(replay,f).item()])
            samples.append(both)
        samples=np.array(samples)
        jac=np.c_[(samples[:,0]-samples[:,1])/(2*h),ctrl["gradient"]]
        errors=abs(jac-grad[:,None])/np.maximum(abs(grad[:,None]),1.)
        probes.append(dict(h=h,samples=samples,jac=jac,errors=errors))
    maxima=np.array([p["errors"] for p in probes]).max(axis=(0,1))
    return dict(vertices=len(v),faces=len(f),closed=closed,volume=val.item(),rel=rel,grad=grad,
                probes=probes,maxima=maxima,ok=closed and abs(rel)<.001 and max(maxima[:2])<1e-5 and maxima[2]<.001)


def main(n):
    rows=[]
    for case in CASES:
        _,points,_=shape(*case)
        x=np.array([*case[:3],0.,0.,0.,13.])
        ref=dict(volume=control(x,points),checks=[])
        for h in STEPS:
            samples=np.array([[control(x+sign*d,points) for sign in (1,-1)] for d in np.eye(len(x))*h])
            ref["checks"].append(dict(h=h,samples=samples,gradient=(samples[:,0]-samples[:,1])/(2*h)))
        for reverse,count in ((False,192),(True,384)):
            model=compile_op(x,points,reverse)
            result=attempt(lambda:test(model,x,count,ref))
            fields=attempt(lambda:check_model(dict(x=x),count,"roundoff",model,NAMES,steps=STEPS))
            print(reverse,count,result.get("exception",result.get("maxima")),fields.get("exception",
                  [p["parameter"] for p in fields.get("probes",[]) if not p["ok"]]),flush=True)
            rows.append(dict(x=x,points=points,count=count,reverse=reverse,reference=ref,mesh=result,
                             fields=fields,ok=result["ok"] and fields["ok"]))
        (OUT/f"grip_grad{n}.json").write_text(json.dumps(dict(environment=environment(),names=NAMES,rows=rows),
                                                       indent=2,default=serialize,allow_nan=False)+"\n")
    return all(q["ok"] for q in rows)


if __name__=="__main__":
    raise SystemExit(int(not main(sys.argv[1])))

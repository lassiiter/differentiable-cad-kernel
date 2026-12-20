"""Compare the same production intersection in STEP, Torch and OpenCASCADE."""
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
from scipy.integrate import quad
import torch

from arc_material import boundary
from cone_tabs import OUT
from models import environment, serialize
from operations import attempt
from trim_fields import check_model, LIMIT, SEED

NAMES = "lower upper height back side floor width rise yaw spin".split()
STEPS = (1e-4, 5e-5)


def compile_part(x, rev):
    m = solidgrad.Model()
    a,b,h,u,v,w,d,k,r,s = [m.param(name,z) for name,z in zip(NAMES,x)]
    c = m.cone(a,b,h,segments=64).rotate(0.,0.,s)
    box = m.cube(23.,d,k).translate(u,v,w).rotate(0.,0.,r)
    return m.compile(box.intersection(c) if rev else c.intersection(box))


def control(x):
    a,b,h,u,v,w,d,k,r,_ = x
    # Rotational symmetry eliminates both angles from the volume.
    def section(z):
        radius = a+(b-a)*z/h
        def primitive(t):
            return .5*(t*np.sqrt(radius**2-t**2)+radius**2*np.arcsin(t/radius))-u*t
        return primitive(v+d)-primitive(v)
    vol = quad(section,w,w+k,epsabs=1e-10,epsrel=1e-12)[0]
    tool = cq.Solid.makeBox(23.,d,k,(u,v,w)).rotate((0,0,0),(0,0,1),r)
    solid = cq.Solid.makeCone(a,b,h).intersect(tool)
    assert solid.isValid() and len(solid.Solids())==1 and abs(solid.Volume()/vol-1)<1e-7
    return solid,vol


def reference(x,p,path):
    s,vol = control(x)
    p.export_step(x.tolist(),path)
    q, = cq.importers.importStep(str(path)).vals()
    valid = q.isValid() and len(q.Solids())==len(q.Shells())==1
    gaps = [boundary(a,b)["max_mm"] for a,b in ((s,q),(q,s))]
    deriv = []
    for step in STEPS:
        vals = []
        for delta in np.eye(len(x))*step:
            pair = [control(x+sign*delta) for sign in (1,-1)]
            vals.append([[obj.Volume(),v] for obj,v in pair])
        y = np.asarray(vals)
        jac = (y[:,0]-y[:,1])/(2*step)
        err = max(abs(jac[:,0]-jac[:,1])/np.maximum(abs(jac[:,1]),1.))
        deriv.append(dict(step=step,volumes=y,jac=jac,error=err))
    return dict(volume=q.Volume(),occt=s.Volume(),integral=vol,area_rel=q.Area()/s.Area()-1,
                valid=valid,gaps=gaps,gradient=deriv,
                ok=valid and max(gaps)<1e-6 and abs(q.Volume()/vol-1)<1e-7 and
                abs(q.Area()/s.Area()-1)<1e-7 and max(d["error"] for d in deriv)<1e-5)


def mesh(x,p,count,ref):
    def fresh(z):
        return p(z,circle_segments=count,height_segments=2,mesh_dtype=torch.float64,
                 retain_handle=True)

    def volume(v,f):
        a,b,c = v[f.long()].unbind(1)
        return (a*torch.linalg.cross(b,c)).sum()/6.

    t = torch.tensor(x,requires_grad=True)
    v,f,meta = fresh(t)
    edges = np.concatenate([f.numpy()[:,[i,(i+1)%3]] for i in range(3)])
    _,counts = np.unique(np.sort(edges,axis=1),axis=0,return_counts=True)
    assert np.all(counts==2) and len(v)-len(counts)+len(f)==2
    assert set(map(tuple,edges))==set(map(tuple,edges[:,::-1]))
    value = volume(v,f)
    grad, = torch.autograd.grad(value,t)
    g = grad.numpy()
    rows = []
    for ctrl in ref["gradient"]:
        step = ctrl["step"]
        samples = []
        identical = 0
        for delta in np.eye(len(x))*step:
            pair = []
            for sign in (1,-1):
                z = x+sign*delta
                q,i,_ = fresh(torch.tensor(z))
                identical += int(torch.equal(i,f))
                buf = meta.handle.evaluate_frozen_f64_bytes(z.tolist())
                a = torch.tensor(np.frombuffer(buf,np.float64).reshape(-1,3))
                pair.append([volume(q,i).item(),volume(a,f).item()])
            samples.append(pair)
        samples = np.array(samples)
        jac = (samples[:,0]-samples[:,1])/(2*step)
        err = abs(np.c_[jac,ctrl["jac"]]-g[:,None])/np.maximum(abs(g[:,None]),1.)
        rows.append(dict(step=step,volumes=samples,identical=identical,jac=jac,
                         errors=err,max_error=err.max(axis=0)))
    worst = np.max([q["max_error"] for q in rows],axis=0)
    rel = value.item()/ref["integral"]-1
    return dict(vertices=len(v),triangles=len(f),volume=value.item(),rel=rel,grad=g,checks=rows,
                worst=worst,ok=abs(rel)<1e-3 and max(worst[:2])<1e-6 and max(worst[2:])<1e-3)


def main(n):
    rows = []
    for a,b in [(12.,26.),(26.,12.),(18.,20.)]:
        for rev in (False,True):
            x = np.array([a,b,40.,12.,1. if rev else -4.,17.,5. if rev else 8.,6.,
                          29. if rev else 0.,-17.])
            p = compile_part(x,rev)
            ref = attempt(lambda:reference(x,p,Path(f"target/occt_inner/block{n}.step")))
            print(a,b,rev,ref["ok"],ref.get("exception"),flush=True)
            for count in (96,384):
                body = attempt(lambda:mesh(x,p,count,ref))
                fields = attempt(lambda:check_model(dict(x=x),count,"roundoff",p,NAMES,steps=STEPS))
                ok = ref["ok"] and body["ok"] and fields["ok"]
                rows.append(dict(x=x,reverse=rev,count=count,reference=ref,mesh=body,
                                 fields=fields,ok=ok))
                print(count,body.get("worst",body.get("exception")),fields["ok"],
                      fields.get("exception"),flush=True)
                data = dict(environment=environment(),parameters=NAMES,steps=STEPS,seed=SEED,
                            limit=LIMIT,columns=["fresh","replay","OCCT","integral"],rows=rows)
                (OUT/f"block{n}.json").write_text(json.dumps(data,indent=2,allow_nan=False,
                                                             default=serialize)+"\n")
    return len(rows)==12 and all(q["ok"] for q in rows)


if __name__=="__main__":
    raise SystemExit(int(not main(int(sys.argv[1]))))

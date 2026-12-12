"""Recover the original five profile rings inside the refined ruled mesh."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.spatial import cKDTree
import torch

from loft_objective import program
from models import environment, serialize

S = np.array([1.,.92,1.,.45,.45])
Z = np.array([0.,.28,.6,.82,1.])
X = np.array([200.,48.,.6])


def expected(n,x):
    height,radius,aspect = x
    # Each ring has sum(cos^2) = sum(sin^2) = n/2.
    r2 = np.sum(S[:3]**2)*(1+aspect**2)+2*np.sum(S[3:]**2)
    value = n*(height**2*(Z@Z)+radius**2*r2/2)
    return value,n*np.array([2*height*(Z@Z),radius*r2,radius**2*aspect*np.sum(S[:3]**2)])


def match(n,z,v):
    height,radius,aspect = z
    angles = np.arange(n)*2*np.pi/n
    points = np.stack([radius*S[:,None]*np.cos(angles),
                       radius*(S*np.array([aspect]*3+[1.,1.]))[:,None]*np.sin(angles),
                       height*Z[:,None]*np.ones(n)],axis=2).reshape(-1,3)
    dist,idx = cKDTree(v.detach().numpy()).query(points,k=2)
    assert len(np.unique(idx[:,0]))==5*n and (dist[:,1]>2*dist[:,0]).all()
    return idx[:,0],dist[:,0].max(),dist[:,1].min()


def run(n,dtype):
    model = program(n)
    x = torch.tensor(X,requires_grad=True)
    exact,jac = expected(n,X)
    def native(t,precision):
        return model(t,circle_segments=96,height_segments=2,mesh_dtype=precision,retain_handle=True)
    v,f,meta = native(x,dtype)
    ids,error,gap = match(n,X,v)
    # Accumulate in double for both differentiable mesh types.
    y = v[ids].double().square().sum()
    grad = torch.autograd.grad(y,x)[0].numpy()
    def sample(z):
        verts,_,_ = native(torch.tensor(z),torch.float64)
        i,err,_ = match(n,z,verts)
        assert err<1e-8
        buf = meta.handle.evaluate_frozen_f64_bytes(z.tolist())
        frozen = np.frombuffer(buf,np.float64).reshape(-1,3)
        return np.array([np.sum(verts.numpy()[i]**2),np.sum(frozen[ids]**2)])
    checks = []
    # Keep each perturbed profile point strictly inside the local replay radius.
    for h in ([5e-4,5e-4,1e-5],[2.5e-4,2.5e-4,5e-6]):
        fd = np.stack([(sample(X+d)-sample(X-d))/(2*step) for step,d in zip(h,np.diag(h))]).T
        rel = abs(fd-grad)/abs(jac)
        checks.append(dict(h=h,fresh=fd[0],frozen=fd[1],relative=rel,ok=rel.max()<1e-6))
    return dict(n=n,dtype=str(dtype),vertices=len(v),triangles=len(f),matched=len(ids),
                max_mm=error,next_mm=gap,value=y.item(),expected=exact,jac=jac,grad=grad,
                checks=checks,ok=error<(1e-5 if dtype==torch.float32 else 1e-8)
                and abs(y.item()/exact-1)<1e-6 and max(abs(grad/jac-1))<1e-6
                and all(q["ok"] for q in checks))


if __name__ == "__main__":
    rows = [run(n,dtype) for n in (16,32) for dtype in (torch.float32,torch.float64)]
    data = dict(environment=environment(),x=X,keys=["height","radius","depth_ratio"],rows=rows)
    for r in rows:
        print(r["n"],r["dtype"],r["ok"],r["grad"],r["max_mm"])
    Path(sys.argv[1]).write_text(json.dumps(data,indent=2,default=serialize,allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in rows)))

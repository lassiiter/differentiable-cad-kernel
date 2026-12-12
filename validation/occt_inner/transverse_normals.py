"""Check signed corner normals from analytic planes and implicit tube walls."""
from collections import Counter
import json
from pathlib import Path
import sys

import numpy as np
import torch

from models import environment, serialize
from operations import attempt
from transverse import CASES, KEYS, ANNULAR, BORE, REMOVE, N, W, D, make

TOL = 1e-8


def check(key,x):
    r,dx,h,z,t,a,b = x
    model = make(key,x,True)
    stock = -1 if key in REMOVE else 1
    tool = -1 if key in BORE else 1
    planes = [
        ("left",[-1,0,0],W/2,stock),("right",[1,0,0],W/2,stock),
        ("front",[0,-1,0],D/2,stock),("back",[0,1,0],D/2,stock),
        ("lower",[a,0,-1],-z,stock),("upper",[-b,0,1],z+t,stock),
        ("base",[0,0,-1],0,tool),("end",[0,0,1],h,tool)]
    return check_planes(model,x,planes,tool,key in ANNULAR)


def check_planes(model,x,planes,tool,annular):
    r,dx,h = x[:3]
    v,f,n,af,*_ = model.forward_with_normals(torch.tensor(x),circle_segments=N,
                                              height_segments=2,mesh_dtype=torch.float64)
    pts = v.numpy()[f.numpy()]
    measured = n.numpy()[af.numpy()]
    assert len(np.unique(af.numpy()))==len(n)
    predicted = np.zeros_like(measured)
    tags = np.full(len(pts),"",dtype="U24")
    # Classify on all three positions alone. A cap triangle can have
    # all three vertices on a rim, so resolve supporting planes first.
    for label,normal,offset,sign in planes:
        plane = np.array(normal)
        mask = np.max(abs(pts@plane-offset),axis=1)<TOL
        assert not np.any(tags[mask]!="")
        predicted[mask] = sign*plane/np.linalg.norm(plane)
        tags[mask] = label

    axis = np.array([dx,3.])/h
    uv = pts[:,:,:2]-pts[:,:,2:]*axis
    radius = np.linalg.norm(uv,axis=2)
    gradient = np.concatenate([uv,(-uv@axis)[:,:,None]],axis=2)
    for factor,sign,label in [(1.,tool,"wall"),(.4,-tool,"inner")]:
        if label=="inner" and not annular:
            continue
        mask = (tags=="") & (np.max(abs(radius-factor*r),axis=1)<TOL)
        g = gradient[mask]
        predicted[mask] = sign*g/np.linalg.norm(g,axis=2,keepdims=True)
        tags[mask] = label
    assert np.all(tags!="")
    diff = np.linalg.norm(predicted-measured,axis=2)
    i,j = np.unravel_index(diff.argmax(),diff.shape)
    cross = np.cross(pts[:,1]-pts[:,0],pts[:,2]-pts[:,0])
    dots = np.sum(cross[:,None,:]*predicted,axis=2)/np.linalg.norm(cross,axis=1)[:,None]
    return dict(vertices=len(v),corners=len(n),triangle_corners=diff.size,faces=dict(Counter(tags.tolist())),
                max_error=diff.max(),min_winding_dot=dots.min(),worst=dict(face=str(tags[i]),point=pts[i,j],
                predicted=predicted[i,j],measured=measured[i,j]),ok=diff.max()<TOL and dots.min()>0)


if __name__=="__main__":
    dest = Path(sys.argv[1])
    data = dict(environment=environment(),parameters=KEYS,tolerance=TOL,segments=N,cases={})
    for key,x in CASES.items():
        row = attempt(lambda:check(key,np.array(x)))
        row.update(x=x)
        print(key,row["ok"],row.get("exception",row.get("max_error")),row.get("min_winding_dot"))
        data["cases"][key] = row
    dest.write_text(json.dumps(data,indent=2,default=serialize,allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))

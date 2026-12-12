"""Material positions and corner normals on every face of a partial revolution."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
import torch

from models import environment, serialize
from operations import attempt
from sectors import AXIS, CASES, make, NAMES, points

SEED = 9201
N = 192
LIMIT = 1e-6


def expected(kind,z,n=N,levels=1):
    a,b,h,angle,pose = z
    verts = points(kind,a,b,h)
    q = np.linspace(0.,np.radians(angle),n+1)
    radial = np.column_stack([np.cos(q),np.sin(q),np.zeros_like(q)])
    up = np.array([0.,0.,1.])
    rotation = Rotation.from_rotvec(np.radians(pose)*np.array(AXIS)/np.linalg.norm(AXIS))
    positions, corners, normals = [], [], []
    for i,(r,t) in enumerate(verts):
        ring = r*radial+t*up
        if r == 0.:
            ring = ring[:1]
        positions.extend(ring)
        for j in [0,-1]:
            corners.append(ring[j])
            normals.append((1 if j else -1)*np.cross(up,radial[j]))
        for step in (-1,1):
            s,w = verts[(i+step)%len(verts)]
            if r == s == 0:
                continue
            dr,dt = (s-r)*step,(w-t)*step
            n = (dt*radial-dr*up)/np.hypot(dt,dr)
            if r == 0.:
                # At a singular apex the kernel uses the axial limit.
                n = np.array([-np.sign(dr)*up])
            corners.extend(ring)
            normals.extend(n)
    for (r,t),(s,w) in zip(verts,verts[1:]+verts[:1]):
        if t==w or r==s==0:
            continue
        # Interior wall columns only. Both end cuts retain one edge
        # between their two profile vertices, as on a partial cylinder.
        dr,dt = s-r,w-t
        norm = (dt*radial[1:-1]-dr*up)/np.hypot(dt,dr)
        for k in range(1,levels):
            f = k/levels
            ring = (r+f*dr)*radial[1:-1]+(t+f*dt)*up
            positions.extend(ring)
            corners.extend(ring)
            normals.extend(norm)
    return rotation.apply(positions), rotation.apply(corners), rotation.apply(normals)


def check(kind,x,reverse,count=N,levels=1):
    p = make(kind,x,reverse)
    def match(t):
        z = t.detach().numpy()
        v,f,n,af,_,meta = p.forward_with_normals(t,circle_segments=count,height_segments=levels,
                                                 mesh_dtype=torch.float64,retain_handle=True)
        lookup = np.full(len(n),-1,dtype=int)
        lookup[af.numpy()] = f.numpy()
        assert np.all(lookup>=0) and np.array_equal(lookup[af.numpy()],f.numpy())
        pos, corners, normal = expected(kind,z,count,levels)
        vv, nn = v.detach().numpy(),n.detach().numpy()
        err, ids = cKDTree(vv).query(pos)
        nc, idx = cKDTree(np.c_[vv[lookup],nn]).query(np.c_[corners,normal])
        report = dict(positions=len(v),normal_count=len(n),expected=len(pos),expected_normals=len(normal),
                      pos_mm=err.max(),corner_error=nc.max(),unique=len(set(idx.tolist())),
                      ok=len(set(ids.tolist()))==len(pos)==len(v) and len(set(idx.tolist()))==len(n)==len(normal)
                      and max(err.max(),nc.max())<1e-8)
        return v,n,ids,idx,meta,report
    t = torch.tensor(x,requires_grad=True)
    v,n,i,j,meta,row = match(t)
    if not row["ok"]:
        return row
    rng = np.random.default_rng(SEED)
    w = [rng.normal(size=(len(ids),3))/np.sqrt(len(ids)) for ids in (i,j)]
    jac = np.stack([torch.autograd.grad((q*torch.tensor(a)).sum(),t,retain_graph=True)[0].numpy()
                    for q,a in zip([v[i],n[j]],w)])
    row.update(jac=jac,probes=[])
    def dot(pos,normals):
        return np.array([(pos*w[0]).sum(),(normals*w[1]).sum()])
    def sample(z):
        pos,_,normals = expected(kind,z,count,levels)
        u,m,ix,jx,_,report = match(torch.tensor(z))
        assert report["ok"], report
        def frozen(fn):
            return np.frombuffer(fn(z.tolist()),np.float64).reshape(-1,3)
        handle = meta.handle
        return dict(x=z,analytic=dot(pos,normals),fresh=dot(u.numpy()[ix],m.numpy()[jx]),
                    frozen=dot(frozen(handle.evaluate_frozen_f64_bytes)[i],
                               frozen(handle.evaluate_frozen_normals_f64_bytes)[j]),stats=report)
    for h in [1e-5,5e-6]:
        for k,e in enumerate(h*np.eye(len(x))):
            lo,hi = sample(x-e),sample(x+e)
            fd = {name:(hi[name]-lo[name])/(2*h) for name in ("fresh","frozen","analytic")}
            delta = {key:abs(value-jac[:,k]) for key,value in fd.items()}
            row["probes"].append(dict(h=h,i=k,minus=lo,plus=hi,fd=fd,absolute=delta,
                                      ok=all(max(q)<LIMIT for q in delta.values())))
    row["ok"] = all(q["ok"] for q in row["probes"])
    return row


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    count = int(sys.argv[2]) if len(sys.argv)>2 else N
    levels = int(sys.argv[3]) if len(sys.argv)>3 else 1
    data = dict(environment=environment(),parameters=NAMES,axis=AXIS,segments=count,height=levels,
                seed=SEED,limit=LIMIT,cases=[])
    for kind in CASES:
        dims = [12.,7.,14.] if kind in ("tube","frustum","tip") else [9.,12.,18.]
        for angle,pose,reverse in [(90.,0.,False),(227.5,31.,True)]:
            x = np.array([*dims,angle,pose])
            row = attempt(lambda:check(kind,x,reverse,count,levels))
            row.update(kind=kind,x=x,reverse=reverse)
            print(kind,angle,row["ok"],row.get("exception","")[:140],row.get("pos_mm"),
                  row.get("corner_error"),row.get("normal_count"),row.get("expected_normals"),flush=True)
            data["cases"].append(row)
            dest.write_text(json.dumps(data,indent=2,allow_nan=False,default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"])))

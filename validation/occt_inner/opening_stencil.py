"""Locate differences in replay and rebuilt volume around a high-resolution blend."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.spatial import cKDTree
import torch

from models import environment, serialize
from openings import X, program


def volume(v, f):
    a,b,c = v[f.long()].unbind(dim=1)
    return (a*torch.linalg.cross(b,c)).sum()/6


def check(n):
    p = program("triangle",X)
    def call(t):
        return p(t, circle_segments=n,height_segments=2,mesh_dtype=torch.float64,retain_handle=True)
    x = torch.tensor(X,requires_grad=True)
    v,f,meta = call(x)
    g = torch.autograd.grad(volume(v,f),x)[0][-1].item()
    def sample(z):
        vf,ff,_ = call(torch.tensor(z))
        try:
            raw = meta.handle.evaluate_frozen_f64_bytes(z.tolist())
        except Exception as exc:
            return dict(fresh=volume(vf,ff).item(),exception=repr(exc),vertices=len(vf),triangles=len(ff))
        replay = torch.tensor(np.frombuffer(raw,np.float64).reshape(-1,3))
        error,ids = cKDTree(vf.numpy()).query(replay.numpy())
        worst = int(error.argmax())
        result = dict(vertices=len(vf),triangles=len(ff),same_faces=torch.equal(ff,f),
                      fresh=volume(vf,ff).item(),frozen=volume(replay,f).item(),
                      max_mm=error.max(),changed=int(sum(error>1e-8)),unique=len(np.unique(ids)),
                      worst=[replay[worst].numpy(),vf[ids[worst]].numpy()])
        if len(np.unique(ids))==len(ids)==len(vf):
            back = np.argsort(ids)
            mapped = back[ff.numpy()]
            def keys(a):
                return set(map(tuple,np.sort(a,axis=1)))
            old = keys(f.numpy())-keys(mapped)
            result.update(changed_triangles=len(old),first_old=[replay[list(k)].numpy() for k in sorted(old)[:2]])
        return result
    row = dict(n=n,jac=g,vertices=len(v),faces=len(f),probes=[])
    for h in (1e-3,1e-4,5e-5,1e-5):
        e = np.eye(6)[-1]*h
        lo,hi = sample(X-e),sample(X+e)
        fd = {key:(hi[key]-lo[key])/(2*h) for key in ("fresh","frozen") if key in lo and key in hi}
        err = {k:abs(q-g)/max(abs(q),100.) for k,q in fd.items()}
        row["probes"].append(dict(h=h,lo=lo,hi=hi,fd=fd,scaled=err,ok=len(fd)==2 and max(err.values())<1e-6))
        print(n,h,err,[(q.get("changed"),q.get("changed_triangles")) for q in (lo,hi)],flush=True)
    row["ok"] = all(q["ok"] for q in row["probes"])
    return row


if __name__=="__main__":
    out = Path(sys.argv[1])
    data = dict(environment=environment(),x=X,cases=[])
    for n in [192,256]:
        data["cases"].append(check(n))
        out.write_text(json.dumps(data,indent=2,allow_nan=False,default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"])))

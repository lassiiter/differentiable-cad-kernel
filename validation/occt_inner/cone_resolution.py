"""Separate mesh derivatives from solid derivatives for a moving rectangular cut."""
import json
import sys

import numpy as np
import torch

from cone_complements import compile_op, OUT
from models import environment, serialize
from operations import attempt
from trim_fields import pair


def volume(v,f):
    a,b,c = v[f.long()].unbind(1)
    return (a*torch.linalg.cross(b,c)).sum()/6.


def check(x,p,count,ref):
    def fresh(t):
        return p(t,circle_segments=count,height_segments=2,mesh_dtype=torch.float64,retain_handle=True)
    t = torch.tensor(x,requires_grad=True)
    v,f,meta = fresh(t)
    vol = volume(v,f)
    grad, = torch.autograd.grad(vol,t)
    g = grad.numpy()

    def faces(i):
        return set(map(tuple,np.sort(i.numpy(),axis=1)))

    base = faces(f)
    rows = []
    for k in (4,6):
        for step in (1e-4,5e-5,2.5e-5):
            changes = []
            for sign in (1,-1):
                z = x+sign*step*np.eye(len(x))[k]
                q,i,_ = fresh(torch.tensor(z))
                raw = meta.handle.evaluate_frozen_f64_bytes(z.tolist())
                a = torch.tensor(np.frombuffer(raw,np.float64).reshape(-1,3))
                if "--match" in sys.argv:
                    ids = pair(a.numpy(),q.numpy())
                    inv = torch.tensor(np.argsort(ids))
                    q,i = q[ids],inv[i.long()]
                assert a.shape==q.shape and abs(q-a).max().item()<1e-7
                changes.append([volume(q,i).item(),volume(a,f).item(),len(base-faces(i))])
            diff = (np.array(changes[0][:2])-changes[1][:2])/(2*step)
            err = abs(diff-g[k])/max(abs(g[k]),1.)
            rows.append(dict(k=k,h=step,pair=changes,central=diff,scaled=err))
    exact = np.array(ref["gradient"][-1]["jac"])
    errors = abs(g[:,None]-exact)/np.maximum(1.,abs(g[:,None]))
    rel = vol.item()/ref["integral"]-1
    return dict(vertices=len(v),triangles=len(f),volume=vol.item(),rel=rel,grad=g,errors=errors,
                checks=rows,ok=abs(rel)<1e-3 and errors.max()<1e-3
                and max(max(c["scaled"]) for c in rows)<1e-6)


def main(n):
    data = json.loads((OUT/f"comb{n}.json").read_bytes())
    assert data["environment"]==environment()
    rows = []
    for case in data["rows"]:
        if case["op"]!="pocket" or case["count"]!=96:
            continue
        x = np.array(case["x"])
        for seg in (64,256):
            p = compile_op(x,"pocket",seg)
            for cnt in (96,192,384,512):
                r = attempt(lambda:check(x,p,cnt,case["reference"]))
                r.update(x=x,segments=seg,count=cnt)
                rows.append(r)
                print(x[0],seg,cnt,r.get("vertices"),np.max(r.get("errors",[-1])),
                      r.get("exception",""),flush=True)
    report = dict(environment=environment(),control=f"comb{n}.json",rows=rows)
    suffix = "_matched" if "--match" in sys.argv else ""
    (OUT/f"res_block{n}{suffix}.json").write_text(json.dumps(report,allow_nan=False,default=serialize,
                                                    indent=2)+"\n")
    return len(rows)==24 and all(r["ok"] for r in rows)


if __name__=="__main__":
    raise SystemExit(int(not main(int(sys.argv[1]))))

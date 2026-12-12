"""Resolution convergence on an annular sector with fixed analytic CAD."""
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
import torch

from bore_grad import metrics
from models import environment, SCRATCH, serialize
from operations import attempt, step_check
from sectors import make, ref

COUNTS = [32,79,128,192,256,384,512,768]


def check(p,x,reference,n,path):
    expected = min(n,512)
    def sample(t):
        return p(t,circle_segments=n,height_segments=1,mesh_dtype=torch.float64,retain_handle=True)
    t = torch.tensor(x,requires_grad=True)
    v,f,meta = sample(t)
    volume = metrics(v,f)[0]
    g = torch.autograd.grad(volume,t)[0].numpy()
    a,b,h,s,_ = x
    angle = np.radians(s)/expected
    m = expected*np.sin(angle)
    theory = (a*a-b*b)*h*m/2
    grad = np.array([a*h*m,-b*h*m,(a*a-b*b)*m/2,(a*a-b*b)*h*np.pi/360*np.cos(angle),0.])
    probes = []
    def value(z):
        u,faces,_ = sample(torch.tensor(z))
        data = meta.handle.evaluate_frozen_f64_bytes(z.tolist())
        y = torch.tensor(np.frombuffer(data,np.float64).reshape(-1,3))
        return np.array([metrics(u,faces)[0].item(),metrics(y,f)[0].item()])
    for step in [1e-5,5e-6]:
        for i,e in enumerate(step*np.eye(len(x))):
            lo,hi = value(x-e),value(x+e)
            fd = (hi-lo)/(2*step)
            probes.append(dict(step=step,i=i,lo=lo,hi=hi,fd=fd,error=max(abs(fd-g[i]))))
    step = step_check(p,x,path,reference)
    digest = sha256(path.read_bytes()).hexdigest()
    edges = f.numpy()[:,[[0,1],[1,2],[2,0]]].reshape(-1,2)
    directed = set(map(tuple,edges))
    closed = len(directed)==len(edges) and all((j,i) in directed for i,j in directed)
    distance = abs(volume.item()/reference.Volume()-1.)
    return dict(request=n,expected=expected,vertices=len(v),triangles=len(f),closed=closed,
                volume=volume.item(),exact_polygon=theory,occt=reference.Volume(),relative=distance,
                native=g,gradient=grad,probes=probes,step=step,digest=digest,
                ok=closed and step["ok"] and len(v)==4*(expected+1) and len(f)==8*expected+4
                and abs(theory-volume.item())<1e-8 and max(abs(g-grad))<1e-5
                and max(q["error"] for q in probes)<1e-5)


if __name__=="__main__":
    out = Path(sys.argv[1])
    x = np.array([12.,7.,14.,348.,31.])
    p = make("tube",x,True)
    s = ref("tube",x)
    rows = []
    for n in COUNTS:
        row = attempt(lambda:check(p,x,s,n,SCRATCH/f"{out.stem}.step"))
        print(n,row["ok"],row.get("vertices"),row.get("relative"),row.get("exception","")[:110],flush=True)
        rows.append(row)
    ok = (all(r["ok"] for r in rows) and len({r["digest"] for r in rows})==1
          and all(a["relative"]>b["relative"] for a,b in zip(rows,rows[1:-1])))
    out.write_text(json.dumps(dict(environment=environment(),x=x,counts=COUNTS,cases=rows,ok=ok),
                              indent=2,allow_nan=False,default=serialize)+"\n")
    raise SystemExit(int(not ok))

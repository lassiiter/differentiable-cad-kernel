"""Test meridian conformity and material derivatives with interior subdivisions."""
import json
from pathlib import Path
import sys

import numpy as np
import torch

from bore_grad import metrics
from models import environment, SCRATCH, serialize
from operations import attempt, step_check
from sectors import CASES, points, make, ref

N = int(sys.argv[2]) if __name__=='__main__' and len(sys.argv)>2 else 79
HEIGHTS = [1,2,5]


def check(kind,x):
    p = make(kind,x,True)
    s = ref(kind,x)
    polygon = points(kind,*x[:3])
    rails = sum(r!=0 for r,_ in polygon)
    walls = sum((a!=0 or b!=0) and y!=z for (a,y),(b,z) in zip(polygon,polygon[1:]+polygon[:1]))
    rows = []
    for levels in HEIGHTS:
        v_expected = len(polygon)+N*rails+(N-1)*(levels-1)*walls
        t = torch.tensor(x,requires_grad=True)
        v,f,_ = p(t,circle_segments=N,height_segments=levels,mesh_dtype=torch.float64)
        m = metrics(v,f)
        grad = torch.stack([torch.autograd.grad(y,t,retain_graph=True)[0] for y in m]).numpy()
        edges = f.numpy()[:,[[0,1],[1,2],[2,0]]].reshape(-1,2)
        directed = set(map(tuple,edges))
        closed = len(directed)==len(edges) and all((j,i) in directed for i,j in directed)
        a,b,c = v.detach()[f.long()].unbind(1)
        area = torch.linalg.cross(b-a,c-a).norm(dim=1).min().item()/2
        values = m.detach().numpy()
        if levels==1:
            base,deriv = values,grad
        err = max(abs(values-base))
        diff = np.max(abs(grad-deriv))
        vol_error = abs(values[0]/s.Volume()-1)
        rows.append(dict(height=levels,walls=walls,vertices=len(v),expected=v_expected,
                         triangles=len(f),closed=closed,min_area=area,values=values,jac=grad,
                         absolute=err,gradient=diff,volume_rel=vol_error,
                         ok=closed and area>1e-12 and len(v)==v_expected and len(f)==2*v_expected-4
                         and err<1e-8 and diff<1e-6 and vol_error<.001))
    step = step_check(p,x,SCRATCH/"sector_height.step",s)
    return dict(step=step,rows=rows,ok=step["ok"] and all(q["ok"] for q in rows))


if __name__=="__main__":
    out = Path(sys.argv[1])
    data = dict(environment=environment(),segments=N,heights=HEIGHTS,cases=[])
    for kind in CASES:
        dims = [12.,7.,14.] if kind in ("tube","frustum","tip") else [9.,12.,18.]
        for angle in (.1,180.,227.5,348.,359.999):
            x = np.array([*dims,angle,31.])
            row = attempt(lambda:check(kind,x))
            row.update(kind=kind,x=x)
            data["cases"].append(row)
            print(kind,angle,row["ok"],[(q["vertices"],q["expected"]) for q in row.get("rows",[])],
                  row.get("exception","")[:100],flush=True)
    out.write_text(json.dumps(data,indent=2,allow_nan=False,default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"])))

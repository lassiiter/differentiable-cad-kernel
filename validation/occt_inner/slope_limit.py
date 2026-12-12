"""One-sided limits of the full Jacobian at a parallel cut."""
import json
from pathlib import Path
import sys

import numpy as np
import torch

from models import environment, serialize
from transverse import make, N, CASES, KEYS, formula, metrics, LIMIT, SCALE

DIRECTIONS = [[1.,0.],[0.,1.],[1.,1.],[1.,-1.]]
STEPS = [1e-2,1e-3,1e-4,1e-5]


def sample(p,x):
    t = torch.tensor(x,requires_grad=True)
    v,f,_ = p(t,circle_segments=N,height_segments=2,mesh_dtype=torch.float64)
    def jac(y):
        return np.stack([torch.autograd.grad(q,t,retain_graph=True)[0].numpy() for q in y])
    native,exact = jac(metrics(v,f)),jac(formula("level",t))
    error = np.max(abs(native-exact)/np.maximum(SCALE[:,None],abs(exact)))
    return dict(x=x,vertices=len(v),triangles=len(f),native=native,exact=exact,
                error=error,ok=error<LIMIT["formula"])


if __name__=="__main__":
    dest = Path(sys.argv[1])
    x = np.array(CASES["level"])
    p = make("level",x,True)
    baseline = sample(p,x)
    data = dict(environment=environment(),keys=KEYS,scale=SCALE,segments=N,baseline=baseline,
                limit=LIMIT["formula"],cases=[])
    for direction in DIRECTIONS:
        e = np.r_[np.zeros(5),direction]
        previous = np.inf
        for h in STEPS:
            a,b = sample(p,x-h*e),sample(p,x+h*e)
            def change(k):
                scale = np.maximum(SCALE[:,None],abs(baseline[k]))
                return max(np.max(abs(r[k]-baseline[k])/scale) for r in (a,b))
            distance = change("native")
            ok = (a["ok"] and b["ok"] and distance<.15*previous and
                  all(r[k]==baseline[k] for r in (a,b) for k in ("vertices","triangles")))
            data["cases"].append(dict(direction=direction,h=h,minus=a,plus=b,change=distance,
                                      analytic_change=change("exact"),ok=ok))
            previous = distance
            print(direction,h,distance,change("exact"),ok)
    dest.write_text(json.dumps(data,indent=2,default=serialize,allow_nan=False)+"\n")
    raise SystemExit(int(not (baseline["ok"] and all(r["ok"] for r in data["cases"]))))

"""Convergence of the triangular opening's volume derivative at the blend radius."""
import json
from pathlib import Path
import sys
import numpy as np
import torch

from bore_grad import LIMIT, SCALE, metrics
from models import environment, serialize
from opening_grad import formula
from openings import program, reference, X


if __name__ == "__main__":
    out = Path(sys.argv[1])
    x = torch.tensor(X, requires_grad=True)
    case = "triangle"
    p = program(case,X)
    truth = formula(case,x)[0]
    expected = torch.autograd.grad(truth,x)[0][-1].item()
    e = 5e-5*np.eye(6)[-1]
    ref = [reference(case,X+s*e).Volume() for s in (-1,1)]
    occt = (ref[1]-ref[0])/1e-4
    data = dict(environment=environment(), x=X, kind=case, step=5e-5, expected=expected,
                volume=truth.item(), occt_samples=ref, occt=occt, limits=LIMIT, scale=SCALE, cases=[])
    for n in [32,64,96,128,160,192,256]:
        def probe(t):
            v,f,_ = p(t, circle_segments=n, height_segments=2, mesh_dtype=torch.float64)
            return metrics(v,f)[0],len(v),len(f)
        vol,nv,nf = probe(x)
        g = torch.autograd.grad(vol,x)[0][-1].item()
        lo,hi = [probe(torch.tensor(X+s*e))[0].item() for s in (-1,1)]
        fd = (hi-lo)/1e-4
        errors = {k: abs(g-q)/max(abs(q),SCALE[0]) for k,q in
                  dict(occt=occt,formula=expected,fresh=fd).items()}
        row = dict(segments=n, vertices=nv, triangles=nf, volume=vol.item(), jac=g,
                   lo=lo, hi=hi, fresh=fd, scaled=errors, ok=all(v<LIMIT[k] for k,v in errors.items()))
        data["cases"].append(row)
        out.write_text(json.dumps(data,indent=2,default=serialize,allow_nan=False)+"\n")
        print(n,nv,g,expected,errors["formula"],flush=True)

"""Probe trim identification, finite differences and the full-turn limit."""
import json
from pathlib import Path
import sys

import numpy as np
import torch

from bore_grad import metrics
from models import environment, SCRATCH, serialize
from operations import attempt, mesh_check, step_check
from sectors import NAMES, make, ref, AXIS

ANGLES = [0.01, 0.1, 1., 10., 90., 179.99, 180., 180.01, 359., 359.99, 359.999, 359.9999]


def motion(p,z):
    t = torch.tensor(z,requires_grad=True)
    def call(x):
        return p(x,circle_segments=192,height_segments=2,mesh_dtype=torch.float64,retain_handle=True)
    v,f,meta = call(t)
    g = torch.autograd.grad(metrics(v,f)[0],t)[0].numpy()
    # Exact volume of the inscribed tube. The angular grid stays fixed.
    steps = 192
    assert len(v)==4*(steps+1)+2*(steps-1)
    a = np.radians(z[3])/steps
    b = steps*np.sin(a)
    jac = np.array([z[0]*z[2]*b,-z[1]*z[2]*b,(z[0]**2-z[1]**2)*b/2,
                    (z[0]**2-z[1]**2)*z[2]*np.pi/360*np.cos(a),0.])
    probes = []
    for h in (1e-5,5e-6):
        def sample(q):
            x = torch.tensor(q)
            m,faces,_ = call(x)
            frozen = meta.handle.evaluate_frozen_f64_bytes(q.tolist())
            a = torch.tensor(np.frombuffer(frozen,np.float64).reshape(-1,3))
            return np.array([metrics(m,faces)[0].item(), metrics(a,f)[0].item()])
        e = np.eye(len(z))[3]*h
        lo,hi = sample(z-e),sample(z+e)
        fd = (hi-lo)/(2*h)
        probes.append(dict(h=h,minus=lo,plus=hi,fd=fd,ok=max(abs(fd-g[3]))<1e-5))
    return dict(vertices=len(v),native=g,expected=jac,probes=probes,
                ok=max(abs(g-jac))<1e-5 and all(q["ok"] for q in probes))


if __name__=="__main__":
    dest = Path(sys.argv[1])
    out = dict(environment=environment(),parameters=NAMES,axis=AXIS,angles=ANGLES,cases=[])
    for angle in ANGLES:
        z = np.array([12.,7.,14.,angle,31.])
        p = make("tube",z,False)
        s = ref("tube",z)
        path = SCRATCH/f"{dest.stem}.step"
        row = dict(x=z,step=attempt(lambda:step_check(p,z,path,s)),
                   mesh=attempt(lambda:mesh_check(p,z,s)),gradient=attempt(lambda:motion(p,z)))
        row["ok"] = all(row[k]["ok"] for k in ("step","mesh","gradient"))
        out["cases"].append(row)
        g = row["gradient"]
        print(angle,row["ok"],g.get("exception","")[:115],flush=True)
        dest.write_text(json.dumps(out,indent=2,allow_nan=False,default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in out["cases"])))

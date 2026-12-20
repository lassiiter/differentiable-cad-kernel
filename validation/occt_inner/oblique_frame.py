"""Check linear, stationary and mixed shears in a moving sketch frame."""
from pathlib import Path
import json
import sys

import solidgrad
import numpy as np
import torch

from bore_grad import check_model, LIMIT, SCALE
from models import SCRATCH, environment, serialize
from oblique import formula, reference, shell
from operations import attempt, mesh_check, step_check
import trim_fields

KEYS = ["tilt_deg", "a", "b", "height", "radius"]
MODES = ("depth", "zero", "square", "product", "cosine", "vector")
SEEDS = [[23.5,0.,0.,12.,5.],[9.75,.87,-1.4,13.,4.]]
N = 128


def shear(mode,a,b,cos):
    if mode in ("depth","zero"):
        return 0*a
    if mode == "square":
        return a*a
    if mode == "product":
        return a*b
    if mode == "cosine":
        return 1-cos(a)
    return a


def build(mode,seed):
    m = solidgrad.Model()
    t,a,b,h,r = [m.param(k,v) for k,v in zip(KEYS,seed)]
    # Degrees keep both central steps inside the 0.001 mm replay
    # radius at the farthest corner of the plate.
    t = t*(np.pi/180)
    c,s = solidgrad.cos(t),solidgrad.sin(t)
    plate = m.sketch(x_dir=(c,0.,-s),y_dir=(0.,1.,0.)).rect(-20,-15,40,30).circle_hole(2,-2,r)
    d = shear(mode,a,b,solidgrad.cos)
    if mode == "depth":
        part = plate.extrude(h)
    elif mode == "zero":
        part = plate.extrude((s*h,0*a,c*h))
    else:
        part = plate.extrude((s*h+c*d,0.,c*h-s*d))
    return m.compile(part)


def ref(mode,x):
    t,a,b,h,r = x
    local = [shear(mode,a,b,np.cos),0.,h,0.,r,2.,-2.]
    return reference("hole",local).rotate((0,0,0),(0,1,0),t)


def analytic(mode,x):
    t,a,b,h,r = x
    t = t*(np.pi/180)
    local = [shear(mode,a,b,torch.cos),0*h,h,0*h,r,h*0+2.,h*0-2.]
    v,area,u,y,w = formula("hole",torch.stack(local))
    return torch.stack([v,area,t.cos()*u+t.sin()*w,y,-t.sin()*u+t.cos()*w])


def run(mode,seed,path):
    m = build(mode,seed)
    target = ref(mode,seed)
    x = np.array(seed)
    step = attempt(lambda:step_check(m,x,path,target))
    geometry = attempt(lambda:shell(target,path)) if step.get("valid") else dict(ok=False)
    mesh = attempt(lambda:mesh_check(m,x,target))
    grad = attempt(lambda:check_model(m,x,N,lambda t:ref(mode,t),lambda t:analytic(mode,t)))
    fields = attempt(lambda:trim_fields.check_model(dict(kind=mode,x=x),N,"roundoff",m,KEYS))
    return dict(x=x,step=step,shell=geometry,mesh=mesh,grad=grad,fields=fields,
                ok=all(r["ok"] for r in (step,geometry,mesh,grad,fields)))


if __name__ == "__main__":
    import operations
    operations.SEGMENTS = N
    dest = Path(sys.argv[1])
    data = dict(environment=environment(),cases={},keys=KEYS,segments=N,limits=operations.LIMITS,
                grad_limits=LIMIT,scale=SCALE,field_limit=trim_fields.LIMIT,seed=trim_fields.SEED)
    for mode in sys.argv[2:] or MODES:
        for i,seed in enumerate(SEEDS):
            key = f"{mode}_{i}"
            row = attempt(lambda:run(mode,seed,SCRATCH/f"{dest.stem}_{key}.step"))
            data["cases"][key] = row
            print(key,row["ok"],row.get("exception","")[:100],row.get("shell",{}).get("kinds"),
                  [(k,q.get("exception","")[:125]) for k,q in row.items() if isinstance(q,dict) and not q["ok"]])
            dest.write_text(json.dumps(data,default=serialize,indent=2,allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))

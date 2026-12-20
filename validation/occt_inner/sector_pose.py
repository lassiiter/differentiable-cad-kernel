"""Check a composed scale, rotation, reflection and translation of each sector."""
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from arc_material import boundary
from bore_grad import LIMIT, SCALE, check_model
from models import environment, SCRATCH, serialize
from operations import attempt, mesh_check, step_check
from sectors import AXIS, CASES, formula, points, ref

NAMES = ["sweep_deg","pose_deg","uniform_scale","mirror_x","translate_z"]


def check(kind,x,path,steps):
    dims = [12.,7.,14.] if kind in ("tube","frustum","tip") else [9.,12.,18.]
    m = solidgrad.Model()
    angle,pose,k,offset,z = [m.param(key,float(value)) for key,value in zip(NAMES,x)]
    body = m.revolve(points(kind,*dims),angle_deg=angle).rotate_axis(AXIS,pose)
    p = m.compile(body.scale(k,k,k).mirror((offset,0,0),(1,0,0)).translate(0.,0.,z))
    def solid(t):
        angle,pose,k,offset,z = map(float,t)
        model = ref(kind,[*dims,angle,pose]).scale(k).mirror("YZ",(offset,0.,0.)).translate((0.,0.,z))
        assert model.isValid() and len(model.Solids())==len(model.Shells())==1
        return model
    def oracle(t):
        v,a,cx,cy,cz = formula(kind,torch.cat([t.new_tensor(dims),t[:2]]))
        k,offset,z = t[2:]
        return torch.stack([v*k**3,a*k**2,2*offset-cx*k,cy*k,cz*k+z])
    shape = solid(x)
    step = attempt(lambda:step_check(p,x,path,shape))
    mesh = attempt(lambda:mesh_check(p,x,shape))
    grad = attempt(lambda:check_model(p,x,257,solid,oracle,steps))
    bounds = dict(ok=False)
    if step.get("valid"):
        s = cq.importers.importStep(str(path)).val()
        a,b = boundary(s,shape),boundary(shape,s)
        bounds = dict(forward=a,reverse=b,ok=max(a["max_mm"],b["max_mm"])<1e-6)
    return dict(step=step,mesh=mesh,gradient=grad,boundary=bounds,
                ok=all(q["ok"] for q in [step,mesh,grad,bounds]))


if __name__=="__main__":
    out = Path(sys.argv[1])
    steps = (1e-5,5e-6) if '--fine' in sys.argv else (1e-4,5e-5)
    rows = []
    for kind in CASES:
        for angle in (90.,180.,227.5):
            x = np.array([angle,31.,1.3,2.5,-3.5])
            r = attempt(lambda:check(kind,x,SCRATCH/f"{out.stem}.step",steps))
            r.update(kind=kind,x=x)
            rows.append(r)
            print(kind,angle,[r.get(k,{}).get("ok") for k in ("step","mesh","boundary","gradient")],
                  r.get("exception",r.get("gradient",{}).get("exception",""))[:130],flush=True)
            out.write_text(json.dumps(dict(environment=environment(),parameters=NAMES,segments=257,
                 limits=LIMIT,scale=SCALE,steps=steps,cases=rows),indent=2,allow_nan=False,default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in rows)))

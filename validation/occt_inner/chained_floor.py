"""Independent checks after each cylinder subtraction in the D4 regression."""
from pathlib import Path
from math import pi
import json
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from arc_material import boundary
from bore_grad import LIMIT, SCALE, check_model
from models import SCRATCH, environment, serialize
from operations import attempt, mesh_check, step_check

NAMES = ["stock","recess","pilot","counterbore"]


def build(k,t):
    m = solidgrad.Model()
    outer,r,b,c = [m.param(name,float(v)) for name,v in zip(NAMES,t)]
    solid = m.cylinder(outer,40.)
    for radius,h,z in [(r,30.,10.),(b,10.,0.),(c,10.,30.)][:k]:
        solid = solid - m.cylinder(radius,h).translate(0.,0.,z)
    return m.compile(solid)


def ref(k,t):
    outer,r,b,c = map(float,t)
    s = cq.Solid.makeCylinder(outer,40.)
    for radius,h,z in [(r,30.,10.),(b,10.,0.),(c,10.,30.)][:k]:
        s = s.cut(cq.Solid.makeCylinder(radius,h,(0.,0.,z)))
    assert s.isValid() and len(s.Solids())==len(s.Shells())==1
    return s


def analytic(k,t):
    outer,r,b,c = t
    radii = [0*b if k==1 else b,r,c if k==3 else r]
    volume,area,first = 0.,0.,0.
    for rad,h,z in zip(radii,[10.,20.,10.],[5.,20.,35.]):
        v = pi*h*(outer**2-rad**2)
        first = first+v*z
        volume = volume+v
        area = area+2*pi*h*(outer+rad)
    area = area+2*pi*(outer**2-radii[0]**2)
    return torch.stack([volume,area,outer*0,outer*0,first/volume])


def check(k,t,path):
    p = build(k,t)
    s = ref(k,t)
    step = attempt(lambda:step_check(p,t,path,s))
    mesh = attempt(lambda:mesh_check(p,t,s))
    grad = attempt(lambda:check_model(p,t,192,lambda q:ref(k,q),lambda q:analytic(k,q)))
    bounds = dict(ok=False)
    if step.get("valid"):
        u = cq.importers.importStep(str(path)).val()
        a,b = boundary(s,u),boundary(u,s)
        bounds = dict(to_ref=a,to_native=b,ok=max(a["max_mm"],b["max_mm"])<1e-6)
    return dict(occt=s.Volume(),analytic=analytic(k,torch.tensor(t)).numpy(),
                step=step,mesh=mesh,gradient=grad,boundary=bounds,
                ok=all(q["ok"] for q in [step,mesh,grad,bounds]))


if __name__=="__main__":
    out = Path(sys.argv[1])
    x = np.array([30.,18.5,10.,24.])
    data = dict(environment=environment(),parameters=NAMES,x=x,segments=192,scale=SCALE,
                limits=LIMIT,cases=[])
    for k in (1,2,3):
        row = attempt(lambda:check(k,x,SCRATCH/f"{out.stem}.step"))
        row["stage"] = k
        print(k,[row.get(q,{}).get("ok") for q in ("step","mesh","gradient","boundary")],
              row.get("exception",row.get("gradient",{}).get("exception",""))[:140],flush=True)
        data["cases"].append(row)
        out.write_text(json.dumps(data,indent=2,allow_nan=False,default=serialize)+"\n")
    raise SystemExit(int(not all(q["ok"] for q in data["cases"])))

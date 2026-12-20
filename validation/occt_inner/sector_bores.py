"""Station preservation after through and blind cuts in a partial turn."""
import json
import math
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from arc_material import boundary
from bore_grad import LIMIT, SCALE, check_model
from models import SCRATCH, environment, serialize
from operations import attempt, mesh_check, step_check

NAMES = ["outer","inner","height","sweep_deg","bore","x","y"]
CASES = ["tube","disk","blind","pair"]


def profile(kind,a,b,h):
    r = 0. if kind=="disk" else b
    return [(r,0.),(a,0.),(a,h),(r,h)]


def bores(kind,d,x,y):
    yield d,x,y,5. if kind=="blind" else -1.
    if kind=="pair":
        yield d*.8,10.,2.75,-1.


def build(kind,t,reverse):
    m = solidgrad.Model()
    a,b,h,angle,d,x,y = [m.param(name,float(v)) for name,v in zip(NAMES,t)]
    poly = profile(kind,a,b,h)
    body = m.revolve(poly[::-1] if reverse else poly,angle_deg=angle)
    for radius,u,v,z in bores(kind,d,x,y):
        body = body - m.cylinder(radius,18.).translate(u,v,z)
    return m.compile(body)


def ref(kind,t):
    a,b,h,angle,d,x,y = map(float,t)
    s = cq.Workplane("XZ").polyline(profile(kind,a,b,h)).close().revolve(angle,(0,0),(0,1)).val()
    for radius,u,v,z in bores(kind,d,x,y):
        s = s.cut(cq.Solid.makeCylinder(radius,18.,(u,v,z)))
    assert s.isValid() and len(s.Solids())==len(s.Shells())==1
    return s


def formula(kind,t):
    a,b,h,angle,d,x,y = t
    r = 0. if kind=="disk" else b
    q = torch.deg2rad(angle)
    base = (a*a-r*r)*q/2
    volume = base*h
    surface = 2*base+h*((a+r)*q+2*(a-r))
    m = (a**3-r**3)*h/3
    moment = torch.stack([m*q.sin(),m*(1-q.cos()),volume*h/2])
    for radius,u,v,z in bores(kind,d,x,y):
        depth = h-max(z,0.)
        removed = math.pi*radius**2*depth
        volume = volume-removed
        moment = moment-torch.stack([removed*u,removed*v,removed*(h-depth/2)])
        surface = surface+2*math.pi*radius*(depth-(radius if z<0 else 0.))
    return torch.cat([torch.stack([volume,surface]),moment/volume])


def check(kind,t,reverse,path):
    p = build(kind,t,reverse)
    s = ref(kind,t)
    step = attempt(lambda:step_check(p,t,path,s))
    mesh = attempt(lambda:mesh_check(p,t,s))
    bounds = dict(ok=False)
    if step.get("valid"):
        body = cq.importers.importStep(str(path)).val()
        a,b = boundary(s,body),boundary(body,s)
        bounds = dict(forward=a,reverse=b,ok=max(a["max_mm"],b["max_mm"])<1e-6)
    grad = attempt(lambda:check_model(p,t,192,lambda z:ref(kind,z),lambda z:formula(kind,z)))
    return dict(step=step,mesh=mesh,boundary=bounds,gradient=grad,
                ok=all(q["ok"] for q in (step,mesh,bounds,grad)))


if __name__=="__main__":
    out = Path(sys.argv[1])
    rows = []
    angles = [90.,180.,227.5]
    if "--extended" in sys.argv:
        angles.extend([120.5,179.99,180.01,348.])
    for kind in CASES:
        for angle in angles:
            t = np.array([12.,7.,14.,angle,.9,6.8,6.2])
            reverse = angle in (227.5,179.99,348.)
            r = attempt(lambda:check(kind,t,reverse,SCRATCH/f"{out.stem}.step"))
            r.update(kind=kind,x=t,reverse=reverse)
            rows.append(r)
            g = r.get("gradient",{})
            print(kind,angle,[r.get(k,{}).get("ok") for k in ("step","mesh","boundary","gradient")],
                  r.get("exception",g.get("exception",""))[:120],
                  max((max(p["relative"]["fresh"]) for p in g.get("probes",[])),default=None),flush=True)
            out.write_text(json.dumps(dict(environment=environment(),parameters=NAMES,
                segments=192,limits=LIMIT,scale=SCALE,cases=rows),indent=2,allow_nan=False,
                default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in rows)))

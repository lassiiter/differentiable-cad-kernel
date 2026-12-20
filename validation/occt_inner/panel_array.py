"""Sewn copies and reversed spline panels under arrays and affine maps."""
import json
from pathlib import Path
import sys
from math import pi

import cadquery as cq
import solidgrad
import numpy as np
import torch

from bore_grad import check_model, LIMIT, SCALE
from models import SCRATCH, environment, serialize
from operations import attempt, mesh_check, step_check, LIMITS
from tolerances import inspect
import trim_fields

KEYS = ["dx", "height", "radius", "spacing", "total_degrees", "stretch"]
X = np.array([4.,12.,6.,64.,330.,1.2])
CASES = ("base","mirror","stretch","union","linear","radial","mirrored","stretched",
         "after_scale","cavity","cavity_mirror")
N = 96
STEPS = (1e-4,5e-5)


def build(kind,x):
    m = solidgrad.Model()
    dx,h,r,p,a,s = [m.param(k,v) for k,v in zip(KEYS,x)]
    plate = m.sketch().rect(-20,-15,40,30).circle_hole(2,-2,r).extrude((dx,3,h))
    if kind in ("mirror","mirrored","cavity_mirror"):
        plate = plate.mirror((0,0,0),(0,1,0))
    if kind in ("stretch","stretched"):
        plate = plate.scale(s,.9,.8)
    if kind == "union":
        part = plate | plate.translate(p,0,0)
    elif kind in ("linear","mirrored","stretched","after_scale"):
        part = plate.linear_pattern((1,0,0),2,p)
        if kind == "after_scale":
            part = part.scale(s,.9,.8)
    elif kind == "radial":
        part = plate.translate(p,0,0).circular_pattern(3,angle_deg=a)
    elif kind.startswith("cavity"):
        part = m.cube(64,64,32).translate(-32,-32,-10)-plate
    else:
        part = plate
    return m.compile(part)


def factors(kind,x):
    if kind in ("stretch","stretched","after_scale"):
        return x[-1],.9,.8
    return 1.,1.,1.


def reference(kind,x):
    dx,h,r,p,angle,_ = x
    a,b,c = factors(kind,x)
    sign = -1 if kind in ("mirror","mirrored","cavity_mirror") else 1
    outer = cq.Workplane("XY").rect(40*a,30*b).val()
    ring = cq.Wire.assembleEdges([
        cq.Edge.makeEllipse(r*a,r*b,(2*a,-sign*2*b,0),(0,0,1),(1,0,0),45*i,45*(i+1))
        for i in range(8)])
    ref = cq.Solid.extrudeLinear(outer,[ring],(a*dx,sign*3*b,c*h))
    if kind in ("linear","mirrored","stretched","after_scale","union"):
        spacing = p*a if kind=="after_scale" else p
        ref = cq.Compound.makeCompound([ref,ref.translate((spacing,0,0))])
    elif kind=="radial":
        first = ref.translate((p,0,0))
        ref = cq.Compound.makeCompound([first.rotate((0,0,0),(0,0,1),i*angle/3) for i in range(3)])
    elif kind.startswith("cavity"):
        ref = cq.Solid.makeBox(64,64,32,(-32,-32,-10)).cut(ref)
    assert ref.isValid()
    return ref


def formula(kind,x):
    dx,h,r,p,angle,_ = x
    a,b,c = factors(kind,x)
    k = pi*r*r
    base = (1200-k)*a*b
    volume = base*c*h
    perimeter = (80*a*torch.hypot(3*b+0*h,c*h)+60*b*torch.hypot(a*dx,c*h))
    # Parameterized inner ellipse crossed with the full extrusion vector.
    t = torch.arange(512,dtype=x.dtype)*(2*pi/512)
    u,v = a*r*t.sin(), b*r*t.cos()
    wall = 2*pi*((c*h)**2*(u*u+v*v)+(3*b*u+a*dx*v)**2).sqrt().mean()
    area = 2*base+perimeter+wall
    mx = a*(dx/2-2*k/(1200-k))
    my = b*(1.5+2*k/(1200-k))
    mz = c*h/2
    if kind in ("mirror","mirrored","cavity_mirror"):
        my = -my
    if kind in ("linear","mirrored","stretched","after_scale","union"):
        mx = mx+(p*a if kind=="after_scale" else p)/2
        volume,area = 2*volume,2*area
    elif kind=="radial":
        theta = torch.arange(3,dtype=x.dtype)*(angle*pi/540)
        cos,sin = theta.cos().mean(),theta.sin().mean()
        mx,my = cos*(mx+p)-sin*my,sin*(mx+p)+cos*my
        volume,area = 3*volume,3*area
    elif kind.startswith("cavity"):
        stock = 64*64*32
        remain = stock-volume
        mx,my,mz = -mx*volume/remain,-my*volume/remain,(6*stock-mz*volume)/remain
        volume,area = remain,area+2*(64*64+2*64*32)
    return torch.stack([volume,area,mx,my,mz])

def boundary(src,dst):
    target = cq.Compound.makeCompound(dst.Shells())
    samples = [v.Center() for v in src.Vertices()]
    samples.extend(e.positionAt(f) for e in src.Edges() for f in (.25,.5,.75))
    distances = [cq.Vertex.makeVertex(*p.toTuple()).distance(target) for p in samples]
    return dict(n=len(samples),max_mm=max(distances),point=samples[np.argmax(distances)].toTuple())


def shell(ref,path):
    s = cq.Compound.makeCompound(cq.importers.importStep(str(path)).vals())
    a,b = boundary(ref,s),boundary(s,ref)
    tol = inspect(s)
    return dict(forward=a,reverse=b,tolerance=tol,
                spline_curves=path.read_text().count("B_SPLINE_CURVE_WITH_KNOTS"),
                ok=tol["max_mm"]<1e-5 and max(a["max_mm"],b["max_mm"])<1e-6)


def run(key,mode,stem):
    assert key in CASES
    model = build(key,X)
    if mode == "fields":
        return trim_fields.check_model(dict(kind=key,x=X),N,"roundoff",model,KEYS,steps=STEPS)
    if mode == "grad":
        return check_model(model,X,N,lambda t:reference(key,t),lambda t:formula(key,t),steps=STEPS)
    path = SCRATCH/f"{stem}_{key}.step"
    ref = reference(key,X)
    obs = np.array([ref.Volume(),ref.Area(),*ref.Center().toTuple()])
    target = formula(key,torch.tensor(X)).numpy()
    step = attempt(lambda: step_check(model,X,path,ref))
    mesh = attempt(lambda: mesh_check(model,X,ref))
    geometry = attempt(lambda: shell(ref,path)) if step.get("valid") else dict(ok=False)
    return dict(occt=obs,formula=target,mesh=mesh,step=step,shell=geometry,
                ok=np.allclose(obs,target,atol=1e-8,rtol=1e-10) and all(r["ok"] for r in (step,mesh,geometry)))


if __name__ == "__main__":
    import operations
    operations.SEGMENTS = N
    dest,mode = Path(sys.argv[1]),sys.argv[2]
    if sys.argv[3:4] == ["local"]:
        # 88 mm lever arm for scale after pattern. Keep motion below 1e-3 mm.
        STEPS = (8e-6,5e-6)
        N = operations.SEGMENTS = int(sys.argv[4])
        del sys.argv[3:5]
    assert mode in ("solid","grad","fields")
    data = dict(environment=environment(),mode=mode,parameters=KEYS,x=X,segments=N,
                limits=LIMITS,grad_limits=LIMIT,scale=SCALE,field_limit=trim_fields.LIMIT,seed=trim_fields.SEED,cases={})
    for key in sys.argv[3:] or CASES:
        row = attempt(lambda:run(key,mode,dest.stem))
        data["cases"][key] = row
        print(key,row["ok"],row.get("exception","")[:140],
              {k:q["ok"] for k,q in row.items() if isinstance(q,dict) and "ok" in q},
              [q.get("i",q.get("parameter")) for q in row.get("probes",[]) if not q["ok"]])
        dest.write_text(json.dumps(data,indent=2,allow_nan=False,default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))

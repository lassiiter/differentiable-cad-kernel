"""Explicit extrusion vectors across a circular sketch, including zero shear."""
import json
from math import pi
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from arc_material import boundary
from bore_grad import check_model, metrics, LIMIT, SCALE
from models import environment, SCRATCH, serialize
from operations import attempt, step_check, mesh_check, LIMITS
from tolerances import inspect
import trim_fields

KEYS = ["dx", "dy", "dz", "corner", "bore", "cx", "cy"]
CASES = {kind+suffix: (kind, [x,y,z,5.,6.,2.,-2.])
         for kind in ("rect","rounded","hole","both","disk")
         for suffix,x,y,z in (("_axial",0.,0.,12.),("_lean",4.,3.,12.))}
CASES.update(back=("both",[-3.,5.,-13.,4.,5.,-3.,2.]),
             steep=("both",[15.,-16.,6.,4.,3.,2.,-1.]),
             rotated=("pose",[4.,-5.,9.,3.,5.,-1.,2.]))
N = 192


def build(kind, seed):
    m = solidgrad.Model()
    dx, dy, dz, r, b, cx, cy = [m.param(k,v) for k,v in zip(KEYS,seed)]
    s = m.sketch()
    if kind == "disk":
        s = (s.move_to(b,0).arc_to(-b,0,center=(0,0),ccw=True)
             .arc_to(b,0,center=(0,0),ccw=True).close())
    elif kind in ("rounded","both","pose"):
        s = s.rounded_rect(-20,-15,40,30,r)
    else:
        s = s.rect(-20,-15,40,30)
    if kind in ("hole","both","pose"):
        s = s.circle_hole(cx,cy,b)
    solid = s.extrude((dx,dy,dz))
    if kind == "pose":
        solid = solid.rotate(23.,0.,0.).translate(-7.,3.,-1.)
    return m.compile(solid)


def partition(wire):
    # OCCT's default area quadrature over an oblique cylindrical
    # extrusion can be inaccurate on a whole turn. Subdivide only
    # the integration domain, leaving each edge exactly circular.
    edges = []
    for e in wire.Edges():
        if e.geomType() == "CIRCLE":
            n = max(1,round(e.Length()/e.radius()*4/pi))
            for i in range(n):
                edges.append(cq.Edge.makeThreePointArc(
                    e.positionAt(i/n),e.positionAt((i+.5)/n),e.positionAt((i+1)/n)))
        else:
            edges.append(e)
    return cq.Wire.assembleEdges(edges)


def reference(kind, x, split=True):
    dx,dy,dz,r,b,cx,cy = x
    if kind == "disk":
        outer = cq.Wire.makeCircle(b,(0,0,0),(0,0,1))
    else:
        outer = cq.Workplane("XY").rect(40,30).val()
        if kind in ("rounded","both","pose"):
            outer = outer.fillet2D(r,outer.Vertices())
    holes = [cq.Wire.makeCircle(b,(cx,cy,0),(0,0,1))] if kind in ("hole","both","pose") else []
    if split:
        outer,holes = partition(outer),[partition(w) for w in holes]
    ref = cq.Solid.extrudeLinear(outer,holes,(dx,dy,dz))
    if kind == "pose":
        ref = ref.rotate((0,0,0),(1,0,0),23.).translate((-7,3,-1))
    assert ref.isValid() and len(ref.Solids()) == len(ref.Shells()) == 1
    return ref


def formula(kind,x):
    dx,dy,dz,r,b,cx,cy = x
    if kind not in ("rounded","both","pose"):
        r = 0*r
    if kind in ("rounded","rect"):
        b = 0*b
    # Integrate the length of the cross product of the in-plane
    # tangent and extrusion vector along one full circular turn.
    theta = torch.arange(512,dtype=x.dtype)*(2*pi/512)
    integral = 2*pi*(dz**2+(dx*theta.cos()+dy*theta.sin())**2).sqrt().mean()
    if kind == "disk":
        area = pi*b*b
        side = b*integral
        u,v = dx/2,dy/2
    else:
        area = 1200-(4-pi)*r*r-pi*b*b
        side = (2*(40-2*r)*torch.hypot(dz,dy)+2*(30-2*r)*torch.hypot(dz,dx)
                +(r+b)*integral)
        u,v = dx/2-pi*b*b*cx/area, dy/2-pi*b*b*cy/area
    w = dz/2
    if kind == "pose":
        a = torch.tensor(23*pi/180,dtype=x.dtype)
        u,v,w = u-7,v*a.cos()-w*a.sin()+3,v*a.sin()+w*a.cos()-1
    return torch.stack([area*dz.abs(),2*area+side,u,v,w])


def shell(ref,path):
    s = cq.Compound.makeCompound(cq.importers.importStep(str(path)).vals())
    a,b = boundary(ref,s),boundary(s,ref)
    tol = inspect(s)
    return dict(forward=a,reverse=b,tolerance=tol,kinds=sorted(set(f.geomType() for f in s.Faces())),
                ok=tol["max_mm"]<1e-5 and max(a["max_mm"],b["max_mm"])<1e-6)


def volume_grad(model,x):
    t = torch.tensor(x,requires_grad=True)
    v,f,_ = model(t,circle_segments=N,mesh_dtype=torch.float64,height_segments=2)
    y = metrics(v,f)
    g = torch.autograd.grad(y[0],t)[0].numpy()
    return dict(mesh=y.detach().numpy(),grad=g,ok=max(abs(g[:2]))<1e-6)


def run(key,mode,stem):
    kind,seed = CASES[key]
    x = np.array(seed)
    model = build(kind,x)
    if mode == "fields":
        return trim_fields.check_model(dict(kind=key,x=x),N,"roundoff",model,KEYS)
    if mode == "grad":
        return check_model(model,x,N,lambda t:reference(kind,t),lambda t:formula(kind,t))
    path = SCRATCH/f"{stem}_{key}.step"
    ref = reference(kind,x,split=mode!="solid")
    obs = np.array([ref.Volume(),ref.Area(),*ref.Center().toTuple()])
    target = formula(kind,torch.tensor(x)).numpy()
    step = attempt(lambda: step_check(model,x,path,ref))
    mesh = attempt(lambda: mesh_check(model,x,ref))
    geometry = attempt(lambda: shell(ref,path)) if step.get("valid") else dict(ok=False)
    grad = attempt(lambda: volume_grad(model,x))
    return dict(occt=obs,formula=target,mesh=mesh,step=step,shell=geometry,grad=grad,
                ok=np.allclose(obs,target,atol=1e-8,rtol=1e-10) and all(r["ok"] for r in (step,mesh,geometry,grad)))


if __name__ == "__main__":
    import operations
    operations.SEGMENTS = N
    dest,mode = Path(sys.argv[1]),sys.argv[2]
    assert mode in ("solid","split","grad","fields")
    data = dict(environment=environment(),mode=mode,parameters=KEYS,segments=N,
                limits=LIMITS,grad_limits=LIMIT,scale=SCALE,field_limit=trim_fields.LIMIT,seed=trim_fields.SEED,cases={})
    for key in sys.argv[3:] or CASES:
        row = attempt(lambda:run(key,mode,dest.stem))
        row["kind"],row["x"] = CASES[key]
        data["cases"][key] = row
        print(key,row["ok"],row.get("exception","")[:140],
              {k:q["ok"] for k,q in row.items() if isinstance(q,dict) and "ok" in q},
              [q.get("i",q.get("parameter")) for q in row.get("probes",[]) if not q["ok"]])
        dest.write_text(json.dumps(data,indent=2,allow_nan=False,default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))

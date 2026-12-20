"""Boolean sections of ruled extrusions. OCCT operates on the uncut solids."""
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from bore_grad import check_model, SCALE, LIMIT
from models import environment, SCRATCH, serialize
import oblique
from operations import attempt, step_check, mesh_check, LIMITS
from panel_array import shell
import trim_fields

KEYS = ["radius","dx","height","start","thickness"]
CASES = {
    "clip": [6.,4.,12.,2.,7.],
    "reverse": [6.,4.,12.,2.,7.],
    "trim": [6.,4.,12.,2.,18.],
    "hole": [6.,4.,12.,2.,7.],
    "blind": [6.,4.,12.,2.,18.],
    "boss": [6.,4.,12.,2.,18.],
    "pair": [6.,4.,12.,2.,7.],
    "two_boss": [6.,4.,12.,2.,7.],
    "top_blind": [5.,-6.,15.,-5.,16.],
    "top_boss": [5.,-6.,15.,-5.,16.],
    "tilted": [6.,4.,12.,2.,7.],
    "mirrored": [6.,4.,12.,2.,18.],
    "plate": [5.,3.,14.,3.,8.],
    "island": [5.,3.,14.,3.,18.],
    "core": [5.,3.,14.,3.,8.],
    "socket": [5.,3.,14.,3.,18.],
}
CLIP = ("clip","reverse","plate")
REMOVE = ("trim","pair")
BORE = ("hole","blind","top_blind","tilted","mirrored","island","core")
PLATE = ("plate","island","core","socket")
N = 256
STEPS = (1e-4,5e-5)


def size(key):
    return (70,60) if key in PLATE else (48,40)


def make(key,x,native,*,occt_scale=1.):
    assert occt_scale>0 and (not native or occt_scale==1.)
    w,d = size(key)
    if native:
        m = solidgrad.Model()
        r,dx,h,z,t = [m.param(k,v) for k,v in zip(KEYS,x)]
        s = m.sketch()
        if key in PLATE:
            s = s.rounded_rect(-20,-15,40,30,4.).circle_hole(2,-2,r)
        else:
            s = (s.move_to(r,0).arc_to(-r,0,center=(0,0),ccw=True)
                 .arc_to(r,0,center=(0,0),ccw=True).close())
        p = s.extrude((dx,3,h))
        box = m.cube(w,d,t).translate(-w/2,-d/2,z)
    else:
        r,dx,h,z,t = x
        kind = "both" if key in PLATE else "disk"
        p = oblique.reference(kind,[dx,3,h,4.,r,2.,-2.])
        box = cq.Solid.makeBox(w,d,t,(-w/2,-d/2,z))
    if key == "tilted":
        def pose(s):
            return s.rotate(27.,0.,0.) if native else s.rotate((0,0,0),(1,0,0),27.)
        p,box = pose(p),pose(box)
    if key == "mirrored":
        p = p.mirror((0,0,0),(0,1,0)) if native else p.mirror("XZ")
    if occt_scale!=1.:
        p,box = p.scale(occt_scale),box.scale(occt_scale)
    if key in CLIP:
        a,b = (box,p) if key=="reverse" else (p,box)
        result = (a & b) if native else a.intersect(b)
    elif key in REMOVE or key in BORE:
        a,b = (p,box) if key in REMOVE else (box,p)
        result = a-b if native else a.cut(b)
    else:
        a,b = (p,box) if key=="top_boss" else (box,p)
        result = (a | b) if native else a.fuse(b)
    if native:
        return m.compile(result)
    assert result.isValid() and len(result.Solids())==(2 if key in ("pair","core") else 1)
    return result


def composite(key,x):
    """OCCT integrals of complete sections, independent of Boolean edge tolerances."""
    r,dx,h,z,t = x
    w,d = size(key)
    lo,hi = max(z,0.),min(h,z+t)
    parts = []
    area = 0.

    def pose(s):
        if key=="tilted":
            return s.rotate((0,0,0),(1,0,0),27.)
        if key=="mirrored":
            return s.mirror("XZ")
        return s

    if key not in CLIP+REMOVE:
        box = pose(cq.Solid.makeBox(w,d,t,(-w/2,-d/2,z)))
        parts.append((box.Volume(),box.Center()))
        area += box.Area()

    if key in CLIP+BORE:
        sections = [(lo,hi)]
    else:
        sections = [(a,b) for a,b in [(0.,lo),(hi,h)] if b>a]
    for a,b in sections:
        kind = "both" if key in PLATE else "disk"
        dt = (b-a)/h
        body = oblique.reference(kind,[dx*dt,3*dt,b-a,4.,r,2.,-2.])
        caps = [f for f in body.Faces() if f.geomType()=="PLANE" and abs(f.normalAt().z)>.999999]
        assert len(caps)==2
        area += body.Area()
        if key not in CLIP+REMOVE:
            # A common face removes a stock patch and cancels the section cap.
            count = int(a>0.)+int(b<h)
            area -= count*sum(f.Area() for f in caps)
        moved = pose(body.translate((dx*a/h,3*a/h,a)))
        parts.append(((-1 if key in BORE else 1)*moved.Volume(),moved.Center()))
    volume = sum(v for v,_ in parts)
    center = sum(v*np.array(p.toTuple()) for v,p in parts)/volume
    return np.r_[volume,area,center]


def formula(key,x):
    r,dx,h,z,t = x
    w,d = size(key)
    kind = "both" if key in PLATE else "disk"
    prism = oblique.formula(kind,torch.stack([dx,0*h+3,h,0*h+4,r,0*h+2,0*h-2]))
    v,a = prism[:2]
    c = prism[2:]
    axis = torch.stack([dx,0*h+3,h])
    start,end = z.clamp(min=0),torch.minimum(z+t,h)
    ratio = (end-start)/h
    section_vol = v*ratio
    section_first = section_vol*(c+((start+end)/(2*h)-.5)*axis)
    cap = v/h
    wall = (a-2*cap)*ratio
    crossings = int(z.item()>0)+int((z+t).item()<h.item())
    if key in CLIP:
        vol,area,first = section_vol,2*cap+wall,section_first
    elif key in REMOVE:
        vol,area,first = v-section_vol,a-wall+2*(crossings-1)*cap,v*c-section_first
    else:
        stock = w*d*t
        flat = 2*(w*d+t*(w+d))
        mass = stock*torch.stack([0*h,0*h,z+t/2])
        if key in BORE:
            vol,area,first = stock-section_vol,flat+wall+2*(1-crossings)*cap,mass-section_first
        else:
            vol,area,first = stock+v-section_vol,flat+a-2*cap-wall,mass+v*c-section_first
    u,v,w = first/vol
    if key == "tilted":
        angle = torch.deg2rad(x.new_tensor(27.))
        v,w = v*angle.cos()-w*angle.sin(),w*angle.cos()+v*angle.sin()
    if key == "mirrored":
        v = -v
    return torch.stack([vol,area,u,v,w])

def run(key,x,mode,stem):
    p = make(key,x,True)
    if mode=="composite":
        return check_model(p,x,N,None,lambda z:formula(key,z),steps=STEPS,observe=lambda z:composite(key,z))
    if mode=="grad":
        return check_model(p,x,N,lambda z:make(key,z,False),lambda z:formula(key,z),steps=STEPS)
    if mode=="fields":
        return trim_fields.check_model(dict(kind=key,x=x),N,"roundoff",p,KEYS,steps=STEPS)
    ref = make(key,x,False)
    path = SCRATCH/f"{stem}_{key}.step"
    obs = np.array([ref.Volume(),ref.Area(),*ref.Center().toTuple()])
    target = formula(key,torch.tensor(x)).numpy()
    step = attempt(lambda:step_check(p,x,path,ref))
    mesh = attempt(lambda:mesh_check(p,x,ref))
    geometry = attempt(lambda:shell(ref,path)) if step.get("valid") else dict(ok=False)
    if mode=="cross":
        parts = composite(key,x)
        actual = np.r_[step["moments"][0],step["area_mm2"],step["moments"][1:4]] if step.get("valid") else None
        return dict(occt=obs,formula=target,sections=parts,mesh=mesh,step=step,shell=geometry,
                    ok=all(q is not None and np.allclose(q,target,atol=1e-8,rtol=1e-10) for q in (parts,actual))
                    and all(r["ok"] for r in (step,mesh,geometry)))
    return dict(occt=obs,formula=target,mesh=mesh,step=step,shell=geometry,
                ok=np.allclose(obs,target,atol=1e-8,rtol=1e-10) and all(r["ok"] for r in (step,mesh,geometry)))


if __name__=="__main__":
    import operations
    operations.SEGMENTS = N
    dest,mode = Path(sys.argv[1]),sys.argv[2]
    assert mode in ("solid","grad","fields","composite","cross")
    data = dict(environment=environment(),mode=mode,parameters=KEYS,segments=N,
                limits=LIMITS,grad_limits=LIMIT,scale=SCALE,field_limit=trim_fields.LIMIT,seed=trim_fields.SEED,cases={})
    for key in sys.argv[3:] or CASES:
        x = np.array(CASES[key])
        row = attempt(lambda:run(key,x,mode,dest.stem))
        row["x"] = x
        data["cases"][key] = row
        print(key,row["ok"],row.get("exception","")[:140],
              {k:q["ok"] for k,q in row.items() if isinstance(q,dict) and "ok" in q},
              [q.get("i",q.get("parameter")) for q in row.get("probes",[]) if not q["ok"]])
        dest.write_text(json.dumps(data,indent=2,allow_nan=False,default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))

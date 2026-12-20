"""Oblique stock with two independently varying Euler angles in degrees."""
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from models import SCRATCH, environment, serialize
from operations import attempt, mesh_check, step_check
from panel_array import shell
import transverse as tr

KEYS = tr.KEYS[:5]+["roll_deg","pitch_deg"]
X = [6.,4.,22.,5.,10.,-8.,10.]
CASES = dict(clip=X,hole=X,bosses=X,ring=[5.,-3.,21.,5.,9.,11.,-13.],pair=X)


def make(key,x,native,*,occt_scale=1.):
    assert occt_scale>0 and (not native or occt_scale==1.)
    w,d = tr.W,tr.D
    if native:
        m = solidgrad.Model()
        r,dx,h,z,t,roll,pitch = [m.param(k,v) for k,v in zip(KEYS,x)]
        sketch = (m.sketch().move_to(r,0).arc_to(-r,0,center=(0,0),ccw=True)
                  .arc_to(r,0,center=(0,0),ccw=True).close())
        if key=="ring":
            sketch = sketch.circle_hole(0,0,.4*r)
        p = sketch.extrude((dx,3,h))
        box = m.cube(w,d,t).translate(-w/2,-d/2,z).rotate(roll,pitch,0)
        if key in ("ring","clip"):
            return m.compile(p & box)
        if key=="pair":
            return m.compile(p-box)
        return m.compile((box-p) if key=="hole" else (box | p))
    r,dx,h,z,t,roll,pitch = x
    def rim(radius):
        return tr.partition(cq.Wire.makeCircle(radius,(0,0,0),(0,0,1)))
    p = cq.Solid.extrudeLinear(rim(r),[rim(.4*r)] if key=="ring" else [],(dx,3,h))
    box = (cq.Solid.makeBox(w,d,t,(-w/2,-d/2,z))
           .rotate((0,0,0),(0,1,0),pitch).rotate((0,0,0),(1,0,0),roll))
    if occt_scale!=1.:
        p,box = p.scale(occt_scale),box.scale(occt_scale)
    if key in ("ring","clip"):
        s = p.intersect(box)
    elif key=="pair":
        s = p.cut(box)
    else:
        s = box.cut(p) if key=="hole" else box.fuse(p)
    assert s.isValid() and len(s.Solids())==(2 if key=="pair" else 1)
    return s


def formula(key,x):
    r,dx,h,z,t,roll,pitch = x
    a,b = torch.deg2rad(roll),torch.deg2rad(pitch)
    normal = torch.stack([b.sin(),-a.sin()*b.cos(),a.cos()*b.cos()])
    axis = torch.stack([dx,0*h+3,h])
    rate = normal@axis
    assert z>r*normal[:2].norm() and z+t+r*normal[:2].norm()<rate
    # Parallel projected rims have identical area. Their common
    # Jacobian is the normal depth divided by the projection rate.
    base = torch.pi*r*r*(.84 if key=="ring" else 1.)
    cap = base*h/rate
    section_volume = cap*t
    section_center = axis*((z+t/2)/rate)
    u = torch.arange(512,dtype=x.dtype)*(2*torch.pi/512)
    wall = (2*torch.pi*r*(1.4 if key=="ring" else 1.)
            *(h*h+(dx*u.cos()+3*u.sin())**2).sqrt().mean())
    area = 2*cap+wall*t/rate
    if key in ("ring","clip"):
        return torch.cat([section_volume[None],area[None],section_center])
    box_volume = tr.W*tr.D*t
    box_area = 2*(tr.W*tr.D+(tr.W+tr.D)*t)
    first = box_volume*normal*(z+t/2)
    if key=="hole":
        vol = box_volume-section_volume
        area = box_area+area-4*cap
    else:
        vol = base*h-section_volume
        first = base*h*axis/2
        if key=="pair":
            area = 2*base+wall-area+4*cap
        else:
            vol = vol+box_volume
            first = first+box_volume*normal*(z+t/2)
            area = box_area+2*base+wall-area
    center = (first-section_center*section_volume)/vol
    return torch.cat([vol[None],area[None],center])


def run(key,x,path):
    p = make(key,x,True)
    ref = make(key,x,False)
    target = formula(key,torch.tensor(x)).numpy()
    step = attempt(lambda:step_check(p,x,path,ref))
    mesh = attempt(lambda:mesh_check(p,x,ref))
    geometry = attempt(lambda:shell(ref,path)) if step.get("valid") else dict(ok=False)
    actual = np.r_[step["moments"][0],step["area_mm2"],step["moments"][1:4]] if step.get("valid") else None
    grad = attempt(lambda:tr.gradients(key,p,x,build=make,analytic_fn=formula,angle_scale=6.))
    field = attempt(lambda:tr.trim_fields.check_model(dict(kind=key,x=x),tr.N,"roundoff",p,KEYS,steps=tr.LOCAL))
    return dict(x=x,occt=tr.observe(ref),formula=target,actual=actual,mesh=mesh,step=step,shell=geometry,
                grad=grad,field=field,ok=actual is not None and np.allclose(actual,target,atol=1e-8,rtol=1e-10)
                and all(q["ok"] for q in (mesh,step,geometry,grad,field)))


if __name__=="__main__":
    import operations
    operations.SEGMENTS = tr.N
    dest = Path(sys.argv[1])
    data = dict(environment=environment(),parameters=KEYS,segments=tr.N,limits=tr.LIMITS,scale=tr.SCALE,
                grad_limits=tr.LIMIT,field_limit=tr.trim_fields.LIMIT,seed=tr.trim_fields.SEED,cases={})
    for key,x in CASES.items():
        row = attempt(lambda:run(key,np.array(x),SCRATCH/f"{dest.stem}_{key}.step"))
        print(key,row["ok"],row.get("exception",""),
              {k:q.get("exception",q["ok"]) for k,q in row.items() if isinstance(q,dict)})
        data["cases"][key] = row
        dest.write_text(json.dumps(data,indent=2,default=serialize,allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))

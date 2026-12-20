"""Analytic partial-turn integrals and independent OCCT, mesh, and derivative oracles."""
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from arc_material import boundary
from bore_grad import check_model, LIMIT, SCALE
from models import environment, SCRATCH, serialize
from operations import attempt, mesh_check, step_check
from tolerances import inspect

CASES = ["tube","frustum","cup","shoulder","tip"]
NAMES = ["a","b","height","angle_deg","pose_deg"]
AXIS = (1., -2., 3.)


def points(kind,a,b,h):
    z = a*0
    if kind == "tube":
        return [(b,z),(a,z),(a,h),(b,h)]
    if kind == "frustum":
        return [(z,z),(a,z),(b,h),(z,h)]
    if kind == "cup":
        return [(z,z),(a,z),(b,h),(b-2,h),(a-2,z+2),(z,z+2)]
    if kind == "shoulder":
        return [(z,z),(a,z),(b,h),(b-2,h),(b-2,h+3),(z,h+3)]
    if kind == "tip":
        return [(z,z),(a,z),(z,h)]
    raise ValueError(kind)


def make(kind,z,reverse):
    m = solidgrad.Model()
    a,b,h,angle,pose = [m.param(k,float(v)) for k,v in zip(NAMES,z)]
    p = points(kind,a,b,h)
    if reverse:
        p.reverse()
    return m.compile(m.revolve(p,angle_deg=angle).rotate_axis(AXIS,pose))


def ref(kind,z):
    a,b,h,angle,pose = map(float,z)
    p = points(kind,a,b,h)
    s = cq.Workplane("XZ").polyline(p).close().revolve(angle,(0,0),(0,1)).val()
    s = s.rotate((0.,0.,0.),AXIS,pose)
    assert s.isValid() and len(s.Solids()) == len(s.Shells()) == 1
    return s


def formula(kind,t):
    a,b,h,angle,pose = t.unbind()
    p = torch.stack([torch.stack(q) for q in points(kind,a,b,h)])
    r,z = p.T
    u,v = p.roll(-1,0).T
    cross = r*v-u*z
    # Signed polygon area and first / second moments in the half-plane.
    m1 = (cross*(r+u)).sum()/6
    m2 = (cross*(r*r+r*u+u*u)).sum()/12
    rz = (cross*(2*r*z+r*v+u*z+2*u*v)).sum()/24
    theta = torch.deg2rad(angle)
    volume = m1*theta
    area = cross.sum()+theta*((r+u)*torch.hypot(r-u,z-v)).sum()/2
    center = torch.stack([m2*theta.sin()/volume,m2*(1-theta.cos())/volume,rz/m1])
    e = t.new_tensor(AXIS)
    e = e/e.norm()
    q = torch.deg2rad(pose)
    result = center*q.cos()+torch.linalg.cross(e,center)*q.sin()+e*e.dot(center)*(1-q.cos())
    return torch.cat([torch.stack([volume,area]),result])


def check(kind,z,reverse,folder):
    p = make(kind,z,reverse)
    refshape = ref(kind,z)
    path = folder/f"{kind}.step"
    shape = attempt(lambda:step_check(p,z,path,refshape))
    mesh = attempt(lambda:mesh_check(p,z,refshape))
    bounds = dict(ok=False)
    if shape.get("valid"):
        s = cq.importers.importStep(str(path)).val()
        a,b = boundary(s,refshape), boundary(refshape,s)
        tol = inspect(s)
        bounds = dict(to_ref=a,from_ref=b,tolerance=tol,
                      ok=max(a["max_mm"],b["max_mm"])<1e-6 and tol["max_mm"]<1e-5)
    grad = attempt(lambda:check_model(p,z,192,lambda t:ref(kind,t),lambda t:formula(kind,t)))
    return dict(step=shape,mesh=mesh,boundary=bounds,gradient=grad,
                ok=all(q["ok"] for q in [shape,mesh,bounds,grad]))


if __name__ == "__main__":
    out = Path(sys.argv[1])
    folder = SCRATCH/out.stem
    folder.mkdir(exist_ok=True,parents=True)
    data = dict(environment=environment(),parameters=NAMES,axis=AXIS,segments=192,mesh_segments=128,
                scale=SCALE,limits=LIMIT,metrics=["volume","area","cx","cy","cz"],cases=[])
    poses = [(90.,0.,False),(227.5,31.,True)]
    if "--extended" in sys.argv:
        poses += [(180.,13.,False),(32.3,-41.,True),(348.,-28.,False)]
    for kind in CASES:
        dims = [12.,7.,14.] if kind in ("tube","frustum","tip") else [9.,12.,18.]
        for angle,pose,reverse in poses:
            z = np.array([*dims,angle,pose])
            row = attempt(lambda:check(kind,z,reverse,folder))
            row.update(kind=kind,x=z,reverse=reverse)
            g = row.get("gradient",{})
            print(kind,angle,[row.get(k,{}).get("ok") for k in ["step","mesh","boundary","gradient"]],
                  row.get("exception",g.get("exception",""))[:160],
                  max((max(q["relative"]["occt"]) for q in g.get("probes",[])),default=None),flush=True)
            data["cases"].append(row)
            out.write_text(json.dumps(data,indent=2,allow_nan=False,default=serialize)+"\n")
    raise SystemExit(int(not all(q["ok"] for q in data["cases"])))

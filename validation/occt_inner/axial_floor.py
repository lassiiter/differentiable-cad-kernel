"""Top and bottom blind cuts after rotating both operands before the Boolean."""
import json
from math import pi, radians, sin, cos
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from arc_material import boundary
from bore_grad import check_model, LIMIT, SCALE
from models import SCRATCH, environment, serialize
from operations import step_check, mesh_check, attempt

AXIS = (0.,1.,0.)


def check(upper,angle,z,path):
    m = solidgrad.Model()
    f = m.param("floor",float(z))
    stock = m.cube(90.,86.,40.).translate(-45.,-43.,0.)
    tool = m.cylinder(34.,43.-f).translate(3.,-2.,f if upper else -3.)
    p = m.compile(stock.rotate_axis(AXIS,angle)-tool.rotate_axis(AXIS,angle))
    def ref(t):
        f = float(t[0])
        s = cq.Solid.makeBox(90.,86.,40.,(-45.,-43.,0.))
        u = cq.Solid.makeCylinder(34.,43.-f,(3.,-2.,f if upper else -3.))
        q = s.cut(u).rotate((0.,0.,0.),AXIS,angle)
        assert q.isValid() and len(q.Shells())==len(q.Solids())==1
        return q
    def formula(t):
        f = t[0]
        d = 40.-f
        removed = pi*34**2*d
        v0 = 90.*86.*40.
        v = v0-removed
        a = 2*(90*86+40*(90+86))+2*pi*34*d
        cx,cy = -3.*removed/v,2.*removed/v
        cz = (20.*v0-removed*(40.-d/2 if upper else d/2))/v
        c,s = cos(radians(angle)),sin(radians(angle))
        return torch.stack([v,a,c*cx+s*cz,cy,c*cz-s*cx])
    x = np.array([z])
    expected = ref(x)
    step = attempt(lambda:step_check(p,x,path,expected))
    mesh = attempt(lambda:mesh_check(p,x,expected))
    grad = attempt(lambda:check_model(p,x,192,ref,formula))
    dist = dict(ok=False)
    if step.get("valid"):
        body = cq.importers.importStep(str(path)).val()
        a,b = boundary(body,expected),boundary(expected,body)
        dist = dict(forward=a,reverse=b,ok=max(a["max_mm"],b["max_mm"])<1e-6)
    return dict(step=step,mesh=mesh,boundary=dist,gradient=grad,
                ok=all(q["ok"] for q in [step,mesh,dist,grad]))


if __name__=="__main__":
    out = Path(sys.argv[1])
    data = dict(environment=environment(),limits=LIMIT,scale=SCALE,segments=192,cases=[])
    for upper in [True,False]:
        for angle in [0.,30.,90.]:
            for z in [.5,5.,12.]:
                row = attempt(lambda:check(upper,angle,z,SCRATCH/f"{out.stem}.step"))
                row.update(upper=upper,angle=angle,floor=z)
                data["cases"].append(row)
                print(upper,angle,z,[row.get(k,{}).get("ok") for k in ("step","mesh","boundary","gradient")],
                      row.get("exception",row.get("gradient",{}).get("exception",""))[:110],flush=True)
                out.write_text(json.dumps(data,indent=2,allow_nan=False,default=serialize)+"\n")
    raise SystemExit(int(not all(q["ok"] for q in data["cases"])))

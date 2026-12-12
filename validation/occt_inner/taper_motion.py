"""Hollow tapered cups, continuum surface and signed axial moments."""
import json
from math import pi
from pathlib import Path
import sys

import cadquery as cq
import numpy as np
import torch

from bore_grad import check_model, LIMIT, SCALE
from models import environment, serialize
from operations import attempt
from step_repeat import compile_part, PARAMS

POINTS = [list(PARAMS.values()), [32., 23., 61., 3.5, 4.5], [20., 24., 43., 1.7, 3.2]]


def ref(z):
    a,b,h,w,d = map(float,z)
    # Independently intersect the flat lip with two conical surfaces.
    shape = cq.Solid.makeCone(a,b,h).cut(cq.Solid.makeCone(a-w,b-w,h-d,(0.,0.,d)))
    assert shape.isValid() and len(shape.Solids()) == len(shape.Shells()) == 1
    return shape


def metrics(t):
    a,b,h,w,d = t.unbind()
    def frustum(l,r,z):
        vol = pi*z*(l*l+l*r+r*r)/3
        moment = pi*z*z*(l*l+2*l*r+3*r*r)/12
        area = pi*(l+r)*((l-r)**2+z*z).sqrt()
        return vol,moment,area
    outer,mo,ao = frustum(a,b,h)
    inner,mi,ai = frustum(a-w,b-w,h-d)
    v = outer-inner
    m = mo-mi-d*inner
    s = ao+ai+pi*(a*a+b*b-(b-w)**2+(a-w)**2)
    return torch.stack([v,s,v*0,v*0,m/v])


if __name__ == "__main__":
    out = Path(sys.argv[1])
    p = compile_part()
    data = dict(environment=environment(),parameters=list(PARAMS),metrics=["volume","area","cx","cy","cz"],
                scale=SCALE,limits=LIMIT,segments=192,cases=[])
    for z in POINTS:
        row = attempt(lambda:check_model(p,np.array(z),192,ref,metrics))
        row["x"] = z
        print(z,row["ok"],row.get("exception",""),flush=True)
        data["cases"].append(row)
        out.write_text(json.dumps(data,indent=2,allow_nan=False,default=serialize)+"\n")
    raise SystemExit(int(not all(q["ok"] for q in data["cases"])))

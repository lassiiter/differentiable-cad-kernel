"""Invert width, depth, height and corner radius using OCCT properties alone."""
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from arc_material import boundary
from models import environment, exact, serialize
from operations import attempt
from pocket_fit import solve_model

STARTS = [[18., 24., 12., 3.], [33., 16., 24., 8.]]
BOUNDS = [[14., 12., 8., 1.], [38., 31., 27., 10.]]
SCALE = np.array([9000., 10., 10., 10., 48., 8., 15., 48., 15., 48., 3600.])
PARAMS = ["width", "depth", "height", "radius"]


def ref(x):
    w,d,h,r = x
    stock = cq.Solid.makeBox(w,d,h)
    tool = cq.Solid.makeCylinder(r,h+10,(0,0,-5))
    s = stock.cut(tool)
    assert s.isValid() and len(s.Solids())==1
    assert abs(s.Volume()-(w*d-np.pi*r*r/4)*h)<1e-8
    return s


def observe(x):
    s = ref(x)
    return np.r_[exact(s), s.Area()]


def model(x):
    m = solidgrad.Model()
    w,d,h,r = [m.param(k,float(v)) for k,v in zip(PARAMS,x)]
    return m.compile(m.cube(w,d,h)-m.cylinder(r,h+4).translate(0,0,-2))


def slopes(x, n):
    p = model(x)
    t = torch.tensor(x, dtype=torch.float64, requires_grad=True)
    v, f, _ = p.forward(t, circle_segments=n, mesh_dtype=torch.float64)
    volume = solidgrad.mass_properties(v,f)["volume"]
    grad = torch.autograd.grad(volume,t)[0].numpy()
    w,d,h,r = x
    analytic = np.array([d*h,w*h,w*d-np.pi*r*r/4,-np.pi*r*h/2])
    records = []
    for step in [1e-4,5e-5]:
        def fd(fun):
            return np.array([(fun(x+q)-fun(x-q))/(2*step) for q in np.eye(4)*step])
        fresh = fd(lambda y: p.capture(y.tolist(),circle_segments=n).volume)
        occt = fd(lambda y: ref(y).Volume())
        records.append(dict(step=step, fresh=fresh, occt=occt,
            rel_fresh=abs(grad/fresh-1), rel_occt=abs(grad/occt-1), rel_ref=abs(occt/analytic-1)))
    return dict(vertices=len(v), volume=volume.item(), analytic=analytic, grad=grad, records=records,
                ok=all(max(a["rel_fresh"])<1e-6 and max(a["rel_occt"])<.001
                       and max(a["rel_ref"])<1e-7 for a in records))


def fit(start, obs, n, path):
    p = model(start) if n else None
    row = solve_model(p,start,obs,observe,BOUNDS,n,scale=SCALE)
    if p:
        for key, delta in [("fit",0.),("edit",np.array([2.,-1.,.8,.6]))]:
            x = row["prediction"] + delta
            p.export_step(x,path)
            s = cq.importers.importStep(str(path)).val()
            target = ref(x)
            gap = [boundary(a,b)["max_mm"] for a,b in [(s,target),(target,s)]]
            row[key] = dict(x=x, volume=s.Volume(), occt=target.Volume(), gap=gap,
                            valid=s.isValid(), shells=len(s.Shells()), solids=len(s.Solids()))
            row["ok"] &= (s.isValid() and len(s.Shells())==len(s.Solids())==1
                          and abs(s.Volume()/target.Volume()-1)<1e-9 and max(gap)<1e-6)
    return row


def run(out):
    withheld = np.array([26.3,19.7,17.2,5.4])
    target = observe(withheld)
    data = dict(environment=environment(), withheld=withheld, observations=target, starts=STARTS,
                bounds=BOUNDS, scale=SCALE, parameters=PARAMS, slopes=[], fits=[])
    for n in (192,384):
        row = attempt(lambda: slopes(withheld,n))
        row["segments"] = n
        print(n,row["ok"],row.get("exception",row.get("grad")),flush=True)
        data["slopes"].append(row)
    for n in (0,192,384):
        for start in STARTS:
            row = attempt(lambda: fit(start,target,n,Path("target/occt_inner")/(out.stem+".step")))
            row.update(start=start,segments=n)
            if "prediction" in row:
                row["error_mm"] = abs(row["prediction"]-withheld)
                row["ok"] &= max(row["error_mm"])<.01
            print(n,row["ok"],row.get("error_mm",row.get("exception")),flush=True)
            data["fits"].append(row)
            out.write_text(json.dumps(data,indent=2,allow_nan=False,default=serialize)+"\n")
    return all(r["ok"] for r in data["fits"]+data["slopes"])


if __name__=="__main__":
    raise SystemExit(int(not run(Path(sys.argv[1]))))

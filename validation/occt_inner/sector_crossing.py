"""Partial revolutions drilled across a curved rim or a radial end."""
import json
import math
from pathlib import Path
import sys

import cadquery as cq
import numpy as np
import torch

from arc_material import boundary
from bore_grad import LIMIT, SCALE, check_model
from models import SCRATCH, environment, serialize
from operations import attempt, mesh_check, step_check
from sector_bores import NAMES, build, ref
from tolerances import inspect


def formula(kind, rim, t):
    a, b, h, deg, r, x, y = t
    angle = torch.deg2rad(deg)
    inner = 0. if kind == "disk" else b
    area = (a*a-inner*inner)*angle/2
    perimeter = (a+inner)*angle + 2*(a-inner)
    moment = (a**3-inner**3)/3
    mx, my = moment*angle.sin(), moment*(1-angle.cos())
    if rim in ("start", "end"):
        # Project onto the inward normal. On the last meridian the
        # normal itself varies with the sweep even for a fixed cutter.
        nx, ny = (0., 1.) if rim == "start" else (angle.sin(), -angle.cos())
        beta = torch.acos(-(nx*x + ny*y)/r)
        removed = r*r*(beta-beta.sin()*beta.cos())
        offset = 2*(r*beta.sin())**3/3
        rx, ry = x*removed+nx*offset, y*removed+ny*offset
        new_edge = 2*r*beta
        old_edge = 2*r*beta.sin()
    else:
        D = torch.hypot(x,y)
        R = a if rim == "outer" else b
        alpha = torch.acos((R*R+D*D-r*r)/(2*R*D))
        beta = torch.acos((r*r+D*D-R*R)/(2*r*D))
        # In the sum of the circular segments the first moments about
        # their centers cancel. Only the cutter segment is translated.
        segment = r*r*(beta-beta.sin()*beta.cos())
        removed = segment + R*R*(alpha-alpha.sin()*alpha.cos())
        if rim == "inner":
            removed = math.pi*r*r-removed
            segment = math.pi*r*r-segment
            beta = math.pi-beta
        rx, ry = x*segment, y*segment
        new_edge, old_edge = 2*r*beta, 2*R*alpha
    depth = h-(5. if kind == "blind" else 0.)
    volume = h*area-depth*removed
    surface = 2*area+h*perimeter+depth*(new_edge-old_edge)
    if kind != "blind":
        surface = surface-2*removed
    z = (h*h*area-depth*removed*(2*h-depth))/2
    return torch.stack([volume,surface,(h*mx-depth*rx)/volume,(h*my-depth*ry)/volume,z/volume])


def check(kind,rim,t,reverse,path):
    p = build(kind,t,reverse)
    s = ref(kind,t)
    step = attempt(lambda:step_check(p,t,path,s))
    mesh = attempt(lambda:mesh_check(p,t,s))
    bounds = dict(ok=False)
    if step.get("valid"):
        body = cq.importers.importStep(str(path)).val()
        a,b = boundary(s,body),boundary(body,s)
        tol = inspect(body)
        bounds = dict(forward=a,reverse=b,tolerances=tol,
                      faces=len(body.Faces()),edges=len(body.Edges()),
                      ok=max(a["max_mm"],b["max_mm"])<1e-6 and tol["max_mm"]<1e-5)
    grad = attempt(lambda:check_model(p,t,192,lambda z:ref(kind,z),lambda z:formula(kind,rim,z)))
    return dict(step=step,mesh=mesh,boundary=bounds,gradient=grad,reference_mm3=s.Volume(),
                ok=all(q["ok"] for q in (step,mesh,bounds,grad)))


if __name__ == "__main__":
    out = Path(sys.argv[1])
    rows = []
    cases = [("tube","outer"),("tube","inner"),("tube","start"),
             ("blind","outer"),("blind","inner"),("blind","start"),("disk","outer")]
    for angle in (list(map(float,sys.argv[2:])) or [90.]):
        for kind,rim in cases:
            radius = 11.7 if rim == "outer" else 7.3
            x,y = (9.5,.3) if rim == "start" else (radius/math.sqrt(2),)*2
            t = np.array([12.,7.,14.,angle,.9,x,y])
            reverse = angle > 180.
            row = attempt(lambda:check(kind,rim,t,reverse,SCRATCH/f"{out.stem}.step"))
            row.update(kind=kind,rim=rim,x=t,reverse=reverse)
            rows.append(row)
            g = row.get("gradient",{})
            print(angle,kind,rim,[row.get(k,{}).get("ok") for k in ("step","mesh","boundary","gradient")],
                  row.get("exception",g.get("exception",""))[:150],
                  [max((max(p["relative"][k]) for p in g.get("probes",[])),default=None)
                   for k in ("fresh","occt","occt_fd")],flush=True)
            out.write_text(json.dumps(dict(environment=environment(),parameters=NAMES,
                segments=192,limits=LIMIT,scale=SCALE,cases=rows),indent=2,allow_nan=False,
                default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in rows)))

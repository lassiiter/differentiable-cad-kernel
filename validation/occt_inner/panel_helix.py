"""Disjoint helical sweeps use the same patch controls as oblique holes."""
from pathlib import Path
import json
from math import ceil, floor, pi
import sys

import cadquery as cq
import solidgrad
import numpy as np
from scipy.spatial import cKDTree
import torch

from geometry import samples, to_shell
from helix import analytic
from helix_samples import LIMITS, SEG, STEPS, surface, to_analytic
from models import SCRATCH, UNITS, environment, exact, serialize
from operations import attempt
from tolerances import inspect
import trim_fields
from tube import smooth

KEYS = ["r","R","pitch","height","turns","spacing"]
TESTS = [[.75,5.,4.,9.,-1.25,30.],[.45,7.,2.,-6.,.72,24.]]


def build(x):
    m = solidgrad.Model()
    *dims,p = [m.param(k,v) for k,v in zip(KEYS,x)]
    return m.compile(m.sweep_helix(*dims,profile_segments=6,path_segments=16)
                     .linear_pattern((1,0,0),2,p))


def step(model,x,path):
    model.export_step(x,path)
    shape = cq.Compound.makeCompound(cq.importers.importStep(str(path)).vals())
    tol = inspect(shape)
    result = dict(tolerance=tol,ok=False,parts=[],
                  spline_curves=path.read_text().count("B_SPLINE_CURVE_WITH_KNOTS"))
    if not shape.isValid() or len(shape.Solids())!=2 or len(shape.Shells())!=2:
        return result
    dims = x[:-1]
    truth = smooth(dims)
    area = analytic(dims)["area"]
    u,t = np.meshgrid(2*pi*(np.arange(11)+.27)/11,np.linspace(0,1,23))
    points = surface(dims,u.ravel(),t.ravel())[0]
    for i,part in enumerate(sorted(shape.Solids(),key=lambda s:s.Center().x)):
        s = part.translate((-i*x[-1],0,0))
        mass = exact(s)
        scaled = abs((mass-truth)/UNITS).max()
        area_rel = abs(s.Area()/area-1)
        forward = to_shell(points,s)
        reverse = to_analytic(samples(s),dims)
        result["parts"].append(dict(mass=mass,truth=truth,scaled=scaled,area_rel=area_rel,
                                    forward=forward,reverse=reverse,
                                    ok=scaled<LIMITS["step_mass_scaled"] and area_rel<LIMITS["step_area_rel"]
                                    and max(forward["max_mm"],reverse["max_mm"])<LIMITS["step_mm"]))
    result["ok"] = tol["max_mm"]<1e-5 and all(q["ok"] for q in result["parts"])
    return result


def lattice(x,pos):
    panels = floor(8*abs(x[4])+.5)+1
    count = panels*max(ceil(16/panels),SEG//8)
    u,t = np.meshgrid(2*pi*np.arange(SEG)/SEG,np.linspace(0,1,count+1))
    pts,normals,tangent = surface(x[:-1],u.ravel(),t.ravel())
    both = np.vstack([pts,pts+[x[-1],0,0]])
    dist,idx = cKDTree(both).query(pos)
    assert len(pos)==len(both)==len(np.unique(idx)) and dist.max()<LIMITS["pos"]
    return dist,idx,both,t.ravel(),normals,tangent


def positions(model,x):
    v,f,_ = model(torch.tensor(x),circle_segments=SEG,mesh_dtype=torch.float64)
    dist,idx,both,*_ = lattice(x,v.numpy())
    return dict(max_mm=dist.max(),vertices=len(v),expected=len(both),triangles=len(f),
                ok=len(v)==len(both)==len(np.unique(idx)) and dist.max()<LIMITS["pos"])


def validate_fields(model,x):
    # A tube has one outward wall normal at each station and one additional
    # cap normal at either end. Identify them from incident triangles alone.
    checks = []

    def keys(z,pos,normal,f,af,lookup):
        dist,idx,_,t,n,tangent = lattice(z,pos)
        node = idx % len(t)
        label = np.zeros(len(normal))
        for end,sign in ((0,-1),(1,1)):
            label[af[np.all(t[node[f]]==end,axis=1)]] = sign
        j = node[lookup]
        expected = np.where(label[:,None]==0,n[j],label[:,None]*tangent[j])
        error = np.linalg.norm(normal-expected,axis=1).max()
        assert error<LIMITS["normal"]
        checks.append(dict(x=z,position_mm=dist.max(),normal=error))
        return np.c_[pos[lookup],label]

    result = trim_fields.check_model(dict(kind="coil",x=x),SEG,"incident",model,KEYS,
                                     steps=STEPS,key_fn=keys)
    return dict(**result,analytic=checks)


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    data = dict(environment=environment(),keys=KEYS,segments=SEG,limits=LIMITS,units=UNITS,
                seed=trim_fields.SEED,field_limit=trim_fields.LIMIT,cases=[])
    for i,values in enumerate(TESTS):
        x = np.array(values)
        p = build(x)
        row = dict(x=x,step=attempt(lambda:step(p,x,SCRATCH/f"{dest.stem}_{i}.step")))
        if sys.argv[2:] == ["incident"]:
            row.update(mesh=attempt(lambda:positions(p,x)),fields=attempt(lambda:validate_fields(p,x)))
        elif not sys.argv[2:]:
            row.update(mesh=attempt(lambda:positions(p,x)),
                       fields=attempt(lambda:trim_fields.check_model(dict(kind="coil",x=x),SEG,
                                      "roundoff",p,KEYS,steps=STEPS)))
        row["ok"] = all(q["ok"] for q in row.values() if isinstance(q,dict))
        print(i,{k:q.get("exception",q["ok"]) for k,q in row.items() if isinstance(q,dict)})
        data["cases"].append(row)
        dest.write_text(json.dumps(data,indent=2,default=serialize,allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"])))

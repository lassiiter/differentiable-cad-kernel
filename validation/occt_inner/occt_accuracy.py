"""Separate Boolean construction, integration and stencil errors in OCCT."""
import json
from pathlib import Path
import sys

import numpy as np
import torch
from OCP.BRep import BRep_Tool
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps

import prism_cut
import transverse
import transverse_pose
from models import environment, serialize
from operations import attempt
from bore_grad import LIMIT, SCALE

FAMILIES = {"wedge":transverse,"pose":transverse_pose,"parallel":prism_cut}
# Each consecutive pair gives an independent-of-formula FD estimate after
# cancelling the leading (quadratic) central-difference error.
STEPS = [.08,.04,.02,.01,.005]
EPS = 1e-11
ROOT = Path(__file__).resolve().parents[2]/"docs/results/occt_inner/fixtures"


def units(g):
    return np.array([g**3,g**2,g,g,g])


def properties(body,g):
    volume,area = GProp_GProps(),GProp_GProps()
    v = BRepGProp.VolumeProperties_s(body.wrapped,volume,EPS)
    a = BRepGProp.SurfaceProperties_s(body.wrapped,area,EPS)
    values = np.r_[volume.Mass(),area.Mass(),volume.CentreOfMass().Coord()]
    return dict(adaptive=values/units(g),ordinary=transverse.observe(body)/units(g),
                estimates=[v,a],solids=len(body.Solids()),shells=len(body.Shells()))


def base(mod,key,x,g):
    s = mod.make(key,x,False,occt_scale=g)
    options = properties(s,g)
    tol = max(BRep_Tool.Tolerance_s(e.wrapped)
              for e in s.Vertices()+s.Edges()+s.Faces())
    return dict(**options,tolerance_mm=tol/g)


def source(family):
    path = ROOT/{"wedge":"transverse_grad122.json","pose":"transverse_pose122.json",
                 "parallel":"prism_cut_composite122.json"}[family]
    data = json.loads(path.read_text())
    assert data["environment"]==environment()
    return data["cases"]


def factor(family,i):
    return 1. if i<5 else (6. if family=="pose" else .05)


def scaled(a,b):
    return np.max(abs(a-b)/np.maximum(SCALE,abs(b)))


def study(family,key,g,record):
    mod = FAMILIES[family]
    x = np.array(mod.CASES[key])
    assert record["ok"] and record["x"]==x.tolist()
    saved = record["grad"] if family=="pose" else record
    jac,expected = np.array(saved["jac"]),np.array(saved["expected"])
    # Recompute the closed-form Jacobian without any mesh differentiation.
    t = torch.tensor(x)
    truth = mod.formula(key,t).numpy()
    check = torch.autograd.functional.jacobian(lambda z:mod.formula(key,z),t).numpy()
    np.testing.assert_allclose(expected,check,atol=1e-10,rtol=1e-12)
    nominal = base(mod,key,x,g)
    probes = []
    for i,axis in enumerate(np.eye(len(x))):
        series = []
        for h in STEPS:
            delta = h*factor(family,i)
            pair = []
            for sign in (-1,1):
                z = x+sign*delta*axis
                body = mod.make(key,z,False,occt_scale=g)
                obs = properties(body,g)
                assert (obs["solids"],obs["shells"])==(nominal["solids"],nominal["shells"])
                pair.append(dict(**obs,formula=mod.formula(key,torch.tensor(z)).numpy()))
            fd = {k:(pair[1][k]-pair[0][k])/(2*delta) for k in ("ordinary","adaptive","formula")}
            row = dict(step=delta,pair=pair,fd=fd,error={k:scaled(v,expected[:,i]) for k,v in fd.items()})
            if series:
                refined = {k:(4*v-series[-1]["fd"][k])/3 for k,v in fd.items()}
                row.update(refined=refined,ref_error={k:scaled(v,expected[:,i]) for k,v in refined.items()},
                           mesh_error=scaled(jac[:,i],refined["adaptive"]))
            series.append(row)
        probes.append(dict(i=i,series=series))
    return dict(x=x,truth=truth,nominal=nominal,expected=expected,native=jac,probes=probes,
                ok=all(p["series"][j]["ref_error"]["adaptive"]<LIMIT["occt_fd"]
                       and p["series"][j]["mesh_error"]<LIMIT["occt"]
                       for p in probes for j in (1,2)))


if __name__=="__main__":
    dest,family,g = Path(sys.argv[1]),sys.argv[2],float(sys.argv[3])
    mod = FAMILIES[family]
    saved = source(family)
    data = dict(environment=environment(),family=family,units_per_mm=g,eps=EPS,steps=STEPS,
                parameters=mod.KEYS,limits=LIMIT,scale=SCALE,cases={})
    for key in sys.argv[4:] or mod.CASES:
        r = attempt(lambda:study(family,key,g,saved[key]))
        data["cases"][key] = r
        print(key,r["ok"],r.get("exception","")[:120],
              [max(p["series"][i]["ref_error"]["adaptive"] for p in r["probes"])
               for i in (1,2,3,4)] if "probes" in r else "")
        dest.write_text(json.dumps(data,default=serialize,allow_nan=False,indent=1)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))

"""Recover four dimensions from OpenCASCADE volume moments, CPU only."""
import json
import sys

import cadquery as cq
import solidgrad
import numpy as np
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
import torch

from cone_tabs import OUT
from models import environment, serialize
from operations import attempt

STARTS = ([17.,24.,10.,6.], [25.,15.,13.,10.])
SCALE = np.array([1.,20.,5.,25.])


def measure(q):
    a,b,u,w = q
    ref = cq.Solid.makeCone(a,b,40.).intersect(cq.Solid.makeBox(25.,w,6.,(u,-w/2,17.)))
    assert ref.isValid() and len(ref.Solids())==1
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(ref.wrapped,props,1e-11)
    mass = props.Mass()
    center = np.array(props.CentreOfMass().Coord())
    inertia = props.MatrixOfInertia()
    diag = np.array([inertia.Value(i,i) for i in (1,2,3)])
    yy = diag.sum()/2-diag[1]+mass*center[1]**2
    return np.array([mass,mass*center[0],mass*(center[2]-20.),yy])


def evaluate(p,q):
    t = torch.tensor(q,requires_grad=True)
    v,f,_ = p(t,mesh_dtype=torch.float64,retain_handle=True)
    tri = (v-torch.tensor([0.,0.,20.]))[f.long()]
    a,b,c = tri.unbind(1)
    mass = (a*torch.linalg.cross(b,c)).sum(dim=1)/6.
    first = (mass[:,None]*tri.sum(1)).sum(0)/4.
    y = tri[:,:,1]
    yy = mass@(y.sum(1).square()+y.square().sum(1))/20.
    fields = torch.stack([mass.sum(), first[0], first[2], yy])
    jac = torch.stack([torch.autograd.grad(r,t,retain_graph=True)[0] for r in fields])
    return fields.detach().numpy(),jac.numpy()


def fit(target,start,segments):
    m = solidgrad.Model()
    a,b,u,w = [m.param(name,val) for name,val in zip(("a","b","back","width"),start)]
    block = m.cube(25.,w,6.).translate(u,w*(-.5),17.)
    p = m.compile(m.cone(a,b,40.,segments=segments).intersection(block))
    q = np.array(start)
    history = []
    for _ in range(15):
        pred,jac = evaluate(p,q)
        residual = (pred-target)/SCALE
        step,_,rank,sv = np.linalg.lstsq(jac/SCALE[:,None],-residual,rcond=None)
        assert rank==4
        row = dict(x=q,moments=pred,jac=jac,step=step,singular=sv,
                   norm=np.linalg.norm(residual),attempts=[])
        history.append(row)
        if np.linalg.norm(step)<1e-8:
            break
        for rate in (1.,.5,.25,.125,.0625):
            trial = q+rate*step
            a,b,u,w = trial
            radii = a+(b-a)*np.array([17.,23.])/40.
            if (min(a,b,u,w)<.1 or abs(a-b)<1e-3 or min(radii)<np.hypot(u,w/2)+.1
                    or max(radii)>u+24.9):
                continue
            score = np.linalg.norm((evaluate(p,trial)[0]-target)/SCALE)
            row["attempts"].append([rate,score])
            if score<row["norm"]:
                q = trial
                break
        else:
            break
    return dict(recovered=q,history=history,independent=measure(q),ok=history[-1]["norm"]<1e-5)


def main(n):
    rows = []
    for truth in ([12.,26.,12.,8.],[26.,12.,11.,7.],[18.,20.,14.,9.]):
        target = measure(truth)
        for start in STARTS:
            for count in (64,256):
                result = attempt(lambda:fit(target,start,count))
                if "recovered" in result:
                    err = max(abs(result["recovered"]-truth))
                    result["max_error"] = err
                    result["ok"] &= err<(1e-3 if count==64 else 1e-4)
                result.update(target=target,truth=truth,start=start,count=count)
                rows.append(result)
                print(truth,start,count,result.get("max_error"),result.get("exception"),flush=True)
    data = dict(environment=environment(),scale=SCALE,rows=rows)
    (OUT/f"block_fit{n}.json").write_text(json.dumps(data,default=serialize,allow_nan=False,
                                                    indent=2)+"\n")
    return len(rows)==12 and all(q["ok"] for q in rows)


if __name__=="__main__":
    raise SystemExit(int(not main(int(sys.argv[1]))))

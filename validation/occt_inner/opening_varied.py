"""Deterministic off-grid poses and dimensions, tested on a single graph per cutter count."""
import json
from pathlib import Path
import sys

import numpy as np
import torch

import openings
from bore_grad import metrics, SCALE
from models import environment, serialize
from opening_sharp import AXIS, PARAMS, build, exact
from operations import attempt

SEED = 73129
LO = [5., 5., 4., -13., -6., -180.]
HI = [21., 14., 13., -4., 6., 180.]


def check(p, pair, z, u):
    kind = "pair" if pair else "boolean"
    def expand(t):
        return np.insert(t,5,0.)
    class Native:
        def __call__(self, t, **kw):
            return p(torch.cat([t[:5],t[6:]]),**kw)

        def export_step(self, t, path):
            return p.export_step(np.delete(t,5),path)
    shape = attempt(lambda:openings.compare(kind,expand(z),None,p=Native()))

    def forward(t):
        return p(t, circle_segments=128, height_segments=2, mesh_dtype=torch.float64,
                 retain_handle=True)
    x = torch.tensor(z,requires_grad=True)
    v, f, meta = forward(x)
    def jac(q):
        return np.stack([torch.autograd.grad(w,x,retain_graph=True)[0].numpy() for w in q])
    native = jac(metrics(v,f))
    expected = jac(exact(pair,x))
    jac_error = (abs(native-expected)/np.maximum(abs(expected),SCALE[:,None])).max()
    projection = native @ u

    def sample(t):
        vv,ff,_ = forward(torch.tensor(t))
        buf = meta.handle.evaluate_frozen_f64_bytes(t.tolist())
        vf = torch.tensor(np.frombuffer(buf,np.float64).reshape(-1,3))
        ref = openings.reference(kind,expand(t),False)
        return dict(fresh=metrics(vv,ff).numpy(), frozen=metrics(vf,f).numpy(),
                    occt=np.array([ref.Volume(),ref.Area(),*ref.Center().toTuple()]),
                    same_faces=torch.equal(f,ff))

    probes = []
    for h in [1e-4,5e-5]:
        lo, hi = sample(z-h*u),sample(z+h*u)
        fd = {k:(hi[k]-lo[k])/(2*h) for k in ("fresh","frozen","occt")}
        error = {k:(abs(projection-d)/np.maximum(abs(d),SCALE)).max() for k,d in fd.items()}
        probes.append(dict(h=h,lo=lo,hi=hi,fd=fd,error=error,ok=max(error.values())<1e-6))
    return dict(shape=shape, jacobian=native, analytic=expected, jac_error=jac_error,
                projection=projection, probes=probes,
                ok=shape["ok"] and jac_error<1e-8 and all(q["ok"] for q in probes))


if __name__ == "__main__":
    path = Path(sys.argv[1])
    openings.SCRATCH = openings.SCRATCH/path.stem
    openings.SCRATCH.mkdir(exist_ok=True,parents=True)
    rng = np.random.default_rng(SEED)
    data = dict(environment=environment(),parameters=PARAMS,axis=AXIS,seed=SEED,
                lo=LO,hi=HI,segments=128,scale=SCALE,metrics=["volume","area","cx","cy","cz"],cases=[])
    points = rng.uniform(LO,HI,size=(16,6))
    directions = rng.normal(size=(16,6))
    for pair in (False,True):
        p = build(pair,True)
        for i,(z,d) in enumerate(zip(points,directions)):
            u = d/np.linalg.norm(d)
            row = attempt(lambda:check(p,pair,z,u))
            row.update(pair=pair,index=i,z=z,direction=u)
            if not row["ok"]:
                print(pair,i,row.get("exception",""),row.get("jac_error"), flush=True)
            data["cases"].append(row)
            path.write_text(json.dumps(data,indent=2,allow_nan=False,default=serialize)+"\n")
    raise SystemExit(int(not all(q["ok"] for q in data["cases"])))

"""Cutter-radius field checks on every vertex, including between trim endpoints."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.spatial import cKDTree
import torch

from models import environment, serialize
from operations import attempt
from sector_bores import build


def check(case):
    t = np.array(case["x"])
    p = build(case["kind"],t,case["reverse"])

    def native(x):
        return p(x,circle_segments=192,height_segments=2,mesh_dtype=torch.float64,retain_handle=True)

    theta = torch.tensor(t,requires_grad=True)
    v,f,meta = native(theta)
    base = v.detach().numpy()
    tree = cKDTree(base)

    def sample(x):
        b,ff,_ = native(torch.tensor(x))
        points = b.numpy()
        dist,idx = cKDTree(points).query(base,k=2)
        assert len(points)==len(base) and len(set(idx[:,0]))==len(base)
        assert np.array_equal(tree.query(points[idx[:,0]])[1],np.arange(len(base)))
        assert np.all(dist[:,0]*2 < dist[:,1])
        frozen = meta.handle.evaluate_frozen_f64_bytes(x.tolist())
        return points[idx[:,0]],np.frombuffer(frozen,np.float64).reshape(-1,3),torch.equal(f,ff)

    stencils = []
    for h in [1e-4,5e-5]:
        e = h*np.eye(7)[4]
        lo,hi = sample(t-e),sample(t+e)
        fresh = (hi[0]-lo[0])/(2*h)
        replay = (hi[1]-lo[1])/(2*h)
        err = np.linalg.norm(fresh-replay,axis=1)
        j = err.argmax()
        native_velocity = np.array([float(torch.autograd.grad(w,theta,retain_graph=True)[0][4])
                                    for w in v[j]])
        diff = np.linalg.norm(native_velocity-fresh[j])
        adj = np.linalg.norm(native_velocity-replay[j])
        worst = dict(node=j,xyz=base[j],fresh=fresh[j],frozen=replay[j],native=native_velocity,
                     native_to_fresh=diff,native_to_frozen=adj)
        stencils.append(dict(h=h,same_faces=[lo[2],hi[2]],worst=worst,
                             point_drift=max(np.linalg.norm(s[0]-s[1],axis=1).max() for s in (lo,hi)),
                             mismatch_count=int(sum(err>1e-6)),max_norm=err[j],
                             ok=max(diff,adj,err[j])<1e-6))
    return dict(nodes=len(base),stencils=stencils,ok=all(s["ok"] for s in stencils))


if __name__ == "__main__":
    folder = Path(__file__).resolve().parents[2]/"docs/results/occt_inner/fixtures"
    rows = []
    for stem in ["sector_crossing76","crossing_wide76"]:
        for case in json.loads((folder/f"{stem}.json").read_text())["cases"]:
            row = attempt(lambda:check(case))
            row.update({k:case[k] for k in ("kind","rim","x","reverse")})
            rows.append(row)
            print(row["kind"],row["rim"],row["x"][3],row["ok"],
                  [q["mismatch_count"] for q in row.get("stencils",[])],
                  row.get("exception","")[:100],flush=True)
            data = dict(environment=environment(),segments=192,limit=1e-6,cases=rows)
            Path(sys.argv[1]).write_text(json.dumps(data,indent=2,allow_nan=False,default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in rows)))

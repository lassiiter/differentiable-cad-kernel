"""Check angular movement at every vertex of the through-cut witness."""
from pathlib import Path
import json
import sys

import numpy as np
import torch

from models import environment, serialize
from sector_bores import build


def check():
    x = 11.7/2**.5
    t = np.array([12.,7.,14.,90.,.9,x,x])
    p = build("tube", t, False)

    def native(z):
        return p(z, circle_segments=192, height_segments=2,
                 mesh_dtype=torch.float64, retain_handle=True)

    theta = torch.tensor(t, requires_grad=True)
    v, f, meta = native(theta)
    xyz = v.detach().numpy()
    e = np.eye(7)[3]*1e-4
    lo, hi = native(torch.tensor(t-e)), native(torch.tensor(t+e))
    assert torch.equal(f,lo[1]) and torch.equal(f,hi[1])
    fresh = (hi[0].numpy()-lo[0].numpy())/.0002

    def frozen(z):
        buf = meta.handle.evaluate_frozen_f64_bytes(z.tolist())
        return np.frombuffer(buf, dtype=np.float64).reshape(-1,3)

    replay = (frozen(t+e)-frozen(t-e))/.0002
    delta = np.linalg.norm(fresh-replay,axis=1)
    rows = []
    for level in np.unique(np.round(xyz[:,2],6)):
        ids = np.where(abs(xyz[:,2]-level)<1e-7)[0]
        j = ids[np.argmax(delta[ids])]
        ad = [float(torch.autograd.grad(w,theta,retain_graph=True)[0][3]) for w in v[j]]
        rows.append(dict(z=level, count=len(ids), changed=sum(delta[ids]>1e-7),
                         worst=j, xyz=xyz[j], fresh=fresh[j], frozen=replay[j], autograd=ad,
                         error=delta[j]))
    # Test projected velocities independently of the location of the worst node.
    rng = np.random.default_rng(7474)
    probes = []
    for _ in range(8):
        w = rng.normal(size=xyz.shape)
        w /= np.linalg.norm(w)
        g = torch.autograd.grad((v*torch.tensor(w)).sum(),theta,retain_graph=True)[0]
        probes.append(dict(autograd=float(g[3]), fresh=float((fresh*w).sum()),
                           frozen=float((replay*w).sum())))
    return dict(environment=environment(), x=t, angle_step=1e-4, segments=192,
                rows=rows, projections=probes,
                ok=max(delta)<1e-7 and all(abs(q["autograd"]-q["fresh"])<1e-7 for q in probes))


if __name__ == "__main__":
    data = check()
    Path(sys.argv[1]).write_text(json.dumps(data,indent=2,default=serialize,allow_nan=False)+"\n")
    print(data["ok"], [(r["count"], r["changed"], r["error"]) for r in data["rows"]])
    raise SystemExit(int(not data["ok"]))

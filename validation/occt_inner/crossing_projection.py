"""Verify both projections of a blind cylindrical intersection onto the opposite cap."""
from pathlib import Path
import json
import sys

import numpy as np
import torch

from models import environment, serialize
from sector_bores import build


def check(d):
    x = d/2**.5
    t = np.array([12.,7.,14.,90.,.9,x,x])
    p = build("blind",t,False)
    theta = torch.tensor(t, requires_grad=True)
    v, f, meta = p(theta,circle_segments=192,height_segments=2,mesh_dtype=torch.float64,
                   retain_handle=True)
    a = v.detach().numpy()

    def frozen(z):
        raw = meta.handle.evaluate_frozen_f64_bytes(z.tolist())
        return np.frombuffer(raw,dtype=np.float64).reshape(-1,3)

    e = np.eye(7)[4]*1e-4
    dv = (frozen(t+e)-frozen(t-e))/.0002
    r = np.linalg.norm(a[:,:2],axis=1)
    b = np.linalg.norm(a[:,:2]-x,axis=1)
    stock_radius = 12. if d>10 else 7.
    points = []
    for j in np.where((abs(r-stock_radius)<1e-7) & (abs(b-.9)<1e-7))[0]:
        ad = np.array([torch.autograd.grad(w,theta,retain_graph=True)[0][4] for w in v[j]])
        # Differentiate both circle equations, including the projected coordinates.
        xy = a[j,:2]
        exact = np.linalg.solve(np.stack([xy,xy-x]),[0.,.9])
        g = np.append(exact,0.)
        points.append(dict(node=j, xyz=a[j], native=ad, analytic=g, frozen=dv[j],
                           max_abs=max(abs(g-ad)), fd_error=max(abs(g-dv[j]))))
    assert len(points)==6 and sorted(round(q["xyz"][2]) for q in points)==[0,0,5,5,14,14]
    return dict(x=t, points=points, ok=all(q["max_abs"]<1e-7 and q["fd_error"]<1e-7 for q in points))


if __name__ == "__main__":
    rows = [check(d) for d in (11.7,7.3)]
    data = dict(environment=environment(), segments=192, radius_step=1e-4, cases=rows)
    Path(sys.argv[1]).write_text(json.dumps(data,indent=2,default=serialize,allow_nan=False)+"\n")
    print([q["ok"] for q in rows],[max(r["max_abs"] for r in q["points"]) for q in rows])
    raise SystemExit(int(not all(q["ok"] for q in rows)))

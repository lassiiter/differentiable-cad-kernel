"""Compare frozen cap triangle winding with its nominal winding."""
import json
from pathlib import Path
import sys

import numpy as np
import torch

from models import environment, serialize
from sector_bores import build


def check(kind, angle, radial, parameter):
    x, y = (9.5, .3) if radial else (7.3/2**.5,)*2
    t = np.array([12.,7.,14.,angle,.9,x,y])
    p = build(kind, t, angle>180)
    v, f, meta = p(torch.tensor(t), circle_segments=192, height_segments=2,
                   mesh_dtype=torch.float64, retain_handle=True)
    xyz = v.numpy()

    def normals(a):
        u,w,z = a[f.numpy()].transpose(1,0,2)
        return np.cross(w-u,z-u)

    n = normals(xyz)
    area = np.linalg.norm(n,axis=1)/2
    q = t+1e-4*np.eye(7)[parameter]
    buf = meta.handle.evaluate_frozen_f64_bytes(q.tolist())
    moved = np.frombuffer(buf,dtype=np.float64).reshape(-1,3)
    flipped = (n*normals(moved)).sum(axis=1)<0
    bad = f[(area<1e-12)|flipped].numpy()
    return dict(kind=kind,x=t,edit=q,min_area=area.min(),flat=int(sum(area<1e-12)),
                inverted=int(sum(flipped)),baseline=xyz[bad],moved=moved[bad],ok=len(bad)==0)


if __name__ == "__main__":
    rows = [check("blind",180.,True,1), check("tube",227.5,False,4),
            check("tube",227.5,True,1),check("blind",227.5,True,1)]
    Path(sys.argv[1]).write_text(json.dumps(dict(environment=environment(),segments=192,cases=rows),
                                          indent=2,default=serialize,allow_nan=False)+"\n")
    print([(r["flat"],r["inverted"]) for r in rows])
    raise SystemExit(int(not all(r["ok"] for r in rows)))

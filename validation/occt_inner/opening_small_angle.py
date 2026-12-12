"""Check rigid motion of each Boolean vertex at small angles in degrees."""
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np
from scipy.spatial.transform import Rotation
from scipy.spatial import cKDTree
import torch

from models import environment, serialize
from opening_sharp import AXIS, PARAMS, Z, build
from openings import reference
from operations import attempt

AX = np.array(AXIS)/np.linalg.norm(AXIS)
BASE = np.array(list(product([-24.,24.],[-16.,16.],[0.,12.])) +
                list(product([-12.,-2.],[-2.,6.],[0.,12.])))
ANGLES = [-1e-4, -1e-5, 0., 1e-6, 1e-5, 5e-5, 1e-4, 2e-4, .01]
STEPS = [4e-7, 2e-7]


def check(p, angle):
    z = Z.copy()
    z[-1] = angle
    def ideal(a):
        return Rotation.from_rotvec(np.radians(a)*AX).apply(BASE)
    def align(v, a):
        expected = ideal(a)
        dist, indices = cKDTree(v).query(expected)
        assert len(v) == len(np.unique(indices)) == len(BASE) and max(dist) < 1e-3
        return indices, float(max(dist))
    def occt(t):
        ref = reference("boolean", np.insert(t,5,0.),False)
        return np.array([v.toTuple() for v in ref.Vertices()])
    def forward(t):
        return p(t, circle_segments=128, height_segments=2, retain_handle=True, mesh_dtype=torch.float64)
    x = torch.tensor(z,requires_grad=True)
    v, f, meta = forward(x)
    ids, error = align(v.detach().numpy(),angle)
    ref = occt(z)
    ri, ref_error = align(ref,angle)
    ordered = v[ids]
    analytic = np.cross(AX,ideal(angle))*np.pi/180
    jac = np.array([torch.autograd.grad(q,x,retain_graph=True)[0][-1].item()
                    for q in ordered.reshape(-1)]).reshape(-1,3)
    def sample(h):
        t = z.copy()
        t[-1] += h
        fresh, faces, _ = forward(torch.tensor(t))
        frozen = np.frombuffer(meta.handle.evaluate_frozen_f64_bytes(t.tolist()),np.float64).reshape(-1,3)
        out = occt(t)
        a = t[-1]
        return dict(fresh=fresh.numpy()[align(fresh.numpy(),a)[0]], frozen=frozen[ids],
                    occt=out[align(out,a)[0]], same_faces=torch.equal(f,faces))
    def diff(a,b):
        return float(np.linalg.norm(a-b,axis=1).max())
    row = dict(native=ordered.detach().numpy(), occt=ref[ri], error_mm=error, occt_error_mm=ref_error,
               derivative=jac, analytic=analytic, analytic_error=diff(jac,analytic), probes=[])
    for h in STEPS:
        lo, hi = sample(-h), sample(h)
        fd = {k:(hi[k]-lo[k])/(2*h) for k in ("fresh","frozen","occt")}
        err = {k:diff(q,jac) for k,q in fd.items()}
        row["probes"].append(dict(h=h,lo=lo,hi=hi,fd=fd,errors=err,ok=max(err.values())<1e-6))
    row["ok"] = (max(error,ref_error)<1e-9 and row["analytic_error"]<1e-8
                 and all(q["ok"] for q in row["probes"]))
    return row


if __name__ == "__main__":
    path = Path(sys.argv[1])
    data = dict(environment=environment(), parameters=PARAMS, x=Z, axis=AXIS, local=BASE,
                angles=ANGLES, steps=STEPS, cases=[])
    for before in (False, True):
        p = build(False,before)
        for a in ANGLES:
            row = attempt(lambda:check(p,a))
            row.update(angle=a,rotate_first=before)
            print(before,a,row["ok"],row.get("error_mm"),row.get("analytic_error"),
                  row.get("exception",""),flush=True)
            data["cases"].append(row)
            path.write_text(json.dumps(data,indent=2,default=serialize,allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"])))

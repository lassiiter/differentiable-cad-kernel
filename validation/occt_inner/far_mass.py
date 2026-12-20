"""World placement sensitivity of closed f64 meshes and native captures."""
import json
import sys
from pathlib import Path

import cadquery as cq
import numpy as np
import torch
import solidgrad
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps

from fixture_summary import text
from models import environment
from rational_reference import OUT

RHO = 2.5
FACES = [[0,2,1],[0,3,2],[4,5,6],[4,6,7],[0,1,5],[0,5,4],
         [2,3,7],[2,7,6],[1,2,6],[1,6,5],[3,0,4],[3,4,7]]
POINTS = np.array([[0,0,0],[4,0,0],[4,3,0],[0,3,0],[0,0,2],[4,0,2],[4,3,2],[0,3,2]], float)


def laws(angle, t, k, h):
    s, c = np.sin(np.radians(angle)), np.cos(np.radians(angle))
    r = np.array([[c,-s,0],[s,c,0],[0.,0.,1.]])
    o = np.array([t, -2*t, 3*t])
    d = np.array([4., 3., 2.])
    if k == 0:
        d = d + [h, 0, 0]
    elif k == 1:
        o = o + [2*h, -3*h, h]
    else:
        d = d + [h, -.5*h+.5*h*h, 2*h]
        o = o + [-h, .25*h, 3*h]
    return d, r, o


def exact(angle, t, k, h):
    d, r, o = laws(angle, t, k, h)
    v = d.prod()
    m = RHO*v
    com = o+r@d/2
    inertia = r@np.diag((d@d-d*d)*m/12)@r.T
    shift = m*((com@com)*np.eye(3)-np.outer(com, com))
    return np.r_[v, m, com, inertia.ravel(), (inertia+shift).ravel()]


def occt(angle, t, k, h):
    d, _, o = laws(angle, t, k, h)
    obj = cq.Solid.makeBox(*d).rotate((0,0,0), (0,0,1), angle).translate(tuple(o))
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(obj.wrapped, props)
    mat = props.MatrixOfInertia()
    return np.r_[props.Mass(), RHO*props.Mass(), props.CentreOfMass().Coord(),
                 [RHO*mat.Value(i,j) for i in range(1,4) for j in range(1,4)]]


def errors(p, ref):
    def err(a, b):
        return float(np.max(abs(np.array(p[a:b])-ref[a:b])))
    return dict(volume=err(0,1), mass=err(1,2), centroid=err(2,5), tensor=err(5,14),
                origin_scaled=err(14,23)/max(1.,float(np.max(abs(ref[14:23])))))


def probe(line):
    angle, t, k, p, dp, volumes, grad = json.loads(line)
    ref = exact(angle, t, k, 0.)
    rate = exact(angle, t, k, 1e-20j).imag/1e-20
    acc = 0. if k != 2 else 2*(1*(-.5)*2+1*3*2+4*(-.5)*2)+4*2
    expected = [ref[0],ref[0],rate[0],ref[0],rate[0],acc,rate[0]]
    _, r, o = laws(angle, t, k, 0.)
    # Differentiate each local vertex coordinate independently with Torch.
    x = torch.tensor(POINTS@r.T, dtype=torch.float64, requires_grad=True)
    y = solidgrad.mass_properties(x, torch.tensor(FACES))["volume"]
    g = torch.autograd.grad(y, x)[0].numpy().ravel()
    checks = errors(p, ref)
    checks.update({"d_"+name:v for name,v in errors(dp, rate).items()})
    checks["grad"] = float(np.max(abs(g-grad)))
    for name, delta in zip(["plain","dual","jvp","nested","nested_rate","acc","reverse"],abs(np.array(volumes)-expected)):
        checks[name] = float(delta)
    return dict(angle=angle,t=t,k=k,values=p,derivatives=dp,volumes=volumes,gradient=grad,
                ref=ref.tolist(),rate=rate.tolist(),acc=acc,errors=checks)


def native(angle, t):
    m = solidgrad.Model()
    body = m.cube(4.,3.,2.).rotate(0.,0.,angle).translate(t,-2*t,3*t)
    h = m.compile(body).capture([])
    v, mass, com, tensor = h.mass_properties(RHO)
    p = np.r_[h.volume,v,mass,com,np.ravel(tensor)]
    faces = np.frombuffer(h.triangles_u32_bytes(), np.uint32).reshape(-1,3)
    balance = {}
    for tri in faces:
        for i, j in zip(tri, np.roll(tri, -1)):
            key = tuple(sorted((int(i),int(j))))
            balance[key] = balance.get(key, 0)+(1 if i<j else -1)
    return dict(vertices=h.num_vertices,triangles=h.num_triangles,unmatched=sum(q!=0 for q in balance.values()),
                values=[float(x) if np.isfinite(x) else None for x in p])


def main(version):
    rows = [probe(line) for line in text(f"far_mass{version}.log").splitlines() if line.strip()]
    obs = []
    for row in rows:
        if row["k"]:
            continue
        angle, t = row["angle"], row["t"]
        ref = occt(angle,t,0,0.)
        trial = dict(angle=angle, t=t, occt=ref.tolist(), exact=row["ref"][:14])
        try:
            trial["native"] = native(angle,t)
        except Exception as exc:
            trial["error"] = repr(exc)
        obs.append(trial)
        print(angle,t,ref[0],ref[5],trial.get("native",{}).get("values",[None]*7)[:7],trial.get("error",""),flush=True)
    fd = []
    # Evaluate the independent CAD differences in its local frame so that
    # a small change of dimensions is resolved even for distant placements.
    for angle in (0.,37.):
        for k in range(3):
            for h in (.001,.0005):
                q = (occt(angle,0.,k,h)-occt(angle,0.,k,-h))/(2*h)
                rate = exact(angle,0.,k,1e-20j).imag[:14]/1e-20
                fd.append(dict(angle=angle,k=k,h=h,fd=q.tolist(),error=float(max(abs(q-rate)))))
    result = dict(environment=environment(), rows=rows, captures=obs, occt_fd=fd)
    (OUT/f"far_mass{version}.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main(int(sys.argv[1]))

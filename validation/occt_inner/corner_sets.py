"""Native closure, independent OCCT geometry and fresh differences on edge bores."""
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from arc_material import boundary
from models import environment, serialize
from fixture_summary import text
from operations import attempt

OUT = Path("docs/results/occt_inner/fixtures")
FIELDS = "vertices edges faces holes half_edges missing inconsistent same ambiguous bad_stars unseen".split()


def topology(n):
    rows = []
    for line in text(f"corner{n}.log").splitlines():
        fields = line.split()
        dims = list(map(float, fields[:8]))
        if fields[8] == "fallback":
            rows.append(dict(x=dims, fallback=True))
            continue
        d = dict(zip(FIELDS, map(int, fields[8:]), strict=True))
        chi = d["vertices"]-d["edges"]+d["faces"]-d["holes"]
        w, depth, height, radius, x, y, z, length = dims
        enclosed = min(x, w-x, y, depth-y) > radius
        through = z <= 0 and z+length >= height
        expected = 0 if enclosed and through else 2
        ok = (chi == expected and 2*d["edges"] == d["half_edges"] and not any(d[k] for k in FIELDS[5:]))
        rows.append(dict(x=dims, ok=ok, chi=chi, expected_chi=expected, **d))
    assert len(rows)==72
    return rows


def model(dims):
    w,d,h,r,x,y,z,depth = dims
    m = solidgrad.Model()
    high = m.param("height", h)
    radius = m.param("radius", r)
    start = high/2 if z > 0 else z
    tool = m.cylinder(radius, high+depth-h, segments=32).translate(x, y, start)
    return m.compile(m.cube(w, d, high)-tool)


def reference(dims, args):
    w,d,_,_,x,y,z,_ = dims
    h,r = args
    start = h/2 if z > 0 else -5.
    return cq.Solid.makeBox(w,d,h).cut(cq.Solid.makeCylinder(r,h+10,(x,y,start)))


def shape(dims, path):
    args = dims[2:4]
    ctrl = reference(dims,args)
    assert ctrl.isValid() and len(ctrl.Solids())==1
    model(dims).export_step(args,path)
    roots = cq.importers.importStep(str(path)).vals()
    assert len(roots)==1
    s = roots[0]
    valid = s.isValid() and len(s.Solids())==len(s.Shells())==1
    row = dict(valid=valid, expected=ctrl.Volume(), volume=s.Volume(), rel=s.Volume()/ctrl.Volume()-1,
               area_rel=s.Area()/ctrl.Area()-1, ok=False)
    if valid:
        row["gaps"] = [boundary(a,b)["max_mm"] for a,b in ((s,ctrl),(ctrl,s))]
        row["ok"] = max(row["gaps"])<1e-6 and max(abs(row["rel"]),abs(row["area_rel"]))<1e-9
    return row


def gradient(dims, n):
    args = np.array(dims[2:4])
    p = model(dims)
    t = torch.tensor(args,requires_grad=True)
    v,f,_ = p.forward(t,circle_segments=n,height_segments=2,mesh_dtype=torch.float64)
    q = f.numpy()
    directed = np.concatenate([q[:,[i,(i+1)%3]] for i in range(3)])
    keys, counts = np.unique(np.sort(directed,axis=1),axis=0,return_counts=True)
    bad = np.count_nonzero(counts!=2)
    repeated = len(directed)-len(np.unique(directed,axis=0))
    a,b,c = v[f.long()].unbind(1)
    min_area = torch.linalg.cross(b-a,c-a).norm(dim=1).min().item()/2
    vol = solidgrad.mass_properties(v,f)["volume"]
    g = torch.autograd.grad(vol,t)[0].numpy()
    rel = vol.item()/reference(dims,args).Volume()-1
    trials = []
    for step in [1e-4,5e-5]:
        def fd(fun):
            return np.array([(fun(args+q)-fun(args-q))/(2*step) for q in step*np.eye(2)])
        fresh = fd(lambda x:p.capture(x.tolist(),circle_segments=n,height_segments=2).volume)
        exact = fd(lambda x:reference(dims,x).Volume())
        trials.append(dict(step=step, fresh=fresh, occt=exact, rel_fresh=abs(g/fresh-1),
                           rel_occt=abs(g/exact-1)))
    ok = (not bad and not repeated and min_area>1e-12 and abs(rel)<.001 and all(
        max(r["rel_fresh"])<1e-5 and max(r["rel_occt"])<.001 for r in trials))
    return dict(vertices=len(v), triangles=len(f), gradient=g, bad_edges=bad, repeated=repeated,
                min_area=min_area, volume=vol.item(), rel=rel, probes=trials, ok=ok)


def main(n):
    rows = topology(n)
    path = Path(f"target/occt_inner/corner_sets{n}.step")
    for i,row in enumerate(rows):
        x = row["x"]
        row["step"] = attempt(lambda: shape(x,path))
        for k in (96,384):
            row[str(k)] = attempt(lambda: gradient(x,k))
        if i%12==11:
            print(i+1,[sum(not a[k]["ok"] for a in rows[:i+1]) for k in ("step","96","384")],flush=True)
            (OUT/f"corner_sets{n}.json").write_text(json.dumps(dict(environment=environment(),
                rows=rows),default=serialize,indent=2,allow_nan=False)+"\n")
    return all(r.get("ok") and all(r[k]["ok"] for k in ("step","96","384")) for r in rows)


if __name__=="__main__":
    raise SystemExit(int(not main(int(sys.argv[1]))))

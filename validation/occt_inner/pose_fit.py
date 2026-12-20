"""Recover blind-bore geometry and rigid pose from the exposed OCCT wall."""
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch
from scipy.spatial.transform import Rotation

from arc_material import boundary
from corner_sets import OUT
from models import environment, serialize
from operations import attempt
from pocket_fit import solve_model

NAMES = ["height","radius","floor","yaw_deg","x","y"]
STARTS = [[14.,3.,4.,-5.,1.,-9.], [23.,7.,10.,-64.,13.,1.]]
BOUNDS = [[12.,2.,2.,-75.,-10.,-20.],[26.,9.,11.,15.,20.,10.]]
SCALE = np.array([10.]*6 + [5.] + [1.]*3)
AXIS = Rotation.from_euler("XYZ",[11.,23.,0.],degrees=True).apply([0.,0.,1.])


def reference(x):
    h,r,floor,yaw,tx,ty = x
    s = cq.Solid.makeBox(26.,20.,h).cut(cq.Solid.makeCylinder(r,30.,(0,0,floor)))
    for axis, a in zip(np.eye(3)[::-1], [yaw,23.,11.]):
        s = s.rotate((0,0,0),tuple(axis),a)
    s = s.translate((tx,ty,4.))
    assert s.isValid() and len(s.Solids())==1
    return s


def observe(x):
    wall, = [f for f in reference(x).Faces() if f.geomType()=="CYLINDER"]
    pts = np.array([v.Center().toTuple() for v in wall.Vertices()])
    assert pts.shape==(4,3)
    low, high = np.split(pts[np.argsort(pts@AXIS)],2)
    return np.r_[low.mean(0), high.mean(0), np.linalg.norm(low[1]-low[0]),
                 wall.normalAt().toTuple()]


def program(x):
    m = solidgrad.Model()
    h,r,z,yaw,tx,ty = [m.param(k,v) for k,v in zip(NAMES,x)]
    s = m.cube(26.,20.,h)-m.cylinder(r,30.).translate(0.,0.,z)
    return m.compile(s.rotate(11.,23.,yaw).translate(tx,ty,4.))


def measure(p,t,n):
    v,f,normals,attr,ids,_ = p.forward_with_normals(
        t,circle_segments=n,height_segments=2,mesh_dtype=torch.float64)
    ids = ids.ravel()
    # The only curved patch spans many distinct normal directions.
    walls = []
    for i in ids.unique():
        slots = attr[ids==i].long().unique()
        unit = normals[slots]
        if (unit.detach()-unit[0].detach()).norm(dim=1).max() > .1:
            walls.append((i,unit))
    (i, unit), = walls
    axis = torch.tensor(AXIS)
    pts = v[f[ids==i].long().unique()]
    z = pts.detach()@axis
    ends = []
    for level in (z.min(),z.max()):
        ring = pts[(z-level).abs()<1e-8]
        # The arc is shorter than half a turn. Its longest chord joins the ends.
        dist = torch.cdist(ring.detach(),ring.detach())
        j = int(dist.argmax())
        ends.append(ring[[j//len(ring), j%len(ring)]])
    mean = unit.mean(0)
    a,b = ends
    return torch.cat([a.mean(0),b.mean(0),(a[1]-a[0]).norm()[None],mean/mean.norm()])


def trial(start,target,n,path):
    p = program(start) if n else None
    row = solve_model(p,start,target,observe,BOUNDS,n,measurement=measure,scale=SCALE)
    if p:
        fit = row["prediction"]
        p.export_step(fit,path)
        s, = cq.importers.importStep(str(path)).vals()
        ctrl = reference(fit)
        gaps = [boundary(a,b)["max_mm"] for a,b in ((s,ctrl),(ctrl,s))]
        valid = s.isValid() and len(s.Solids())==len(s.Shells())==1
        rel = s.Volume()/ctrl.Volume()-1
        row.update(valid=valid,rel=rel,gaps=gaps)
        row["ok"] &= valid and max(gaps)<1e-6 and abs(rel)<1e-9
    return row


def main(n):
    withheld = np.array([17.2,5.4,8.6,-37.,7.,-5.])
    target = observe(withheld)
    rows = []
    for start in STARTS:
        for count in [0,96,384]:
            row = attempt(lambda:trial(start,target,count,Path(f"target/occt_inner/pose_fit{n}.step")))
            row.update(start=start,segments=count)
            if "prediction" in row:
                row["error"] = abs(row["prediction"]-withheld)
                row["ok"] &= max(row["error"])<1e-6
            rows.append(row)
            print(count,row["ok"],row.get("nfev"),row.get("error",row.get("exception")),flush=True)
            data = dict(environment=environment(),parameters=NAMES,withheld=withheld,target=target,
                        starts=STARTS,bounds=BOUNDS,scale=SCALE,rows=rows)
            (OUT/f"pose_fit{n}.json").write_text(json.dumps(data,indent=2,allow_nan=False,
                                                            default=serialize)+"\n")
    return all(t["ok"] for t in rows)


if __name__=="__main__":
    raise SystemExit(int(not main(int(sys.argv[1]))))

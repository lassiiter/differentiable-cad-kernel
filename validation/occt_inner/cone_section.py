"""OCCT sections on finite frusta versus the actual Rust SSI output."""
import json
import math
import sys
from functools import lru_cache
from pathlib import Path

import cadquery as cq
import numpy as np
from OCP.BRepAlgoAPI import BRepAlgoAPI_Section
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.GCPnts import GCPnts_AbscissaPoint
from scipy.integrate import quad

from fixture_summary import text
from models import environment, serialize

OUT = Path("docs/results/occt_inner/fixtures")


@lru_cache(None)
def reference(a,b,h,d):
    # Work in the local frame to avoid conflating OCCT large-placement
    # resolution with the supplied kernel's translation sensitivity.
    s = cq.Solid.makeCone(a,b,h)
    wall, = [f for f in s.Faces() if f.geomType()=="CONE"]
    plane = cq.Face.makePlane(4*max(a,b,h),4*max(a,b,h),(0,d,h/2),(0,1,0))
    op = BRepAlgoAPI_Section(wall.wrapped,plane.wrapped)
    op.Build()
    assert op.IsDone()
    edges = cq.Shape.cast(op.Shape()).Edges()
    assert all(e.geomType()==("LINE" if d==0 else "HYPERBOLA") for e in edges)
    return edges


def point_gap(point, lines):
    starts = np.concatenate([p[:-1] for p in lines])
    delta = np.concatenate([p[1:]-p[:-1] for p in lines])
    frac = np.sum((point-starts)*delta,axis=1)/np.sum(delta*delta,axis=1)
    q = starts + np.clip(frac,0,1)[:,None]*delta
    return np.linalg.norm(q-point,axis=1).min()


def check(a,b,h,d,t,chains):
    edges = reference(a,b,h,d)
    r = dict(occt=len(edges), native=len(chains), offset=d, translation=t,
             frustum=[a,b,h],points=[len(p) for p in chains])
    if not edges or not chains:
        return dict(**r, ok=not edges and not chains)
    ctrl = cq.Compound.makeCompound(edges)
    # Each endpoint of the analytic section must meet a chain endpoint.
    ends = np.vstack([q[[0,-1]] for q in chains])
    exact = np.array([v.toTuple() for e in edges for v in (e.startPoint(),e.endPoint())])
    distances = np.linalg.norm(ends[:,None,:]-exact[None,:,:],axis=2)
    end = max(distances.min(0).max(), distances.min(1).max())
    rev = max(point_gap(np.array(e.positionAt(u).toTuple()), chains)
              for e in edges for u in np.linspace(0.,1.,65))
    direct = max(cq.Vertex.makeVertex(*q).distance(ctrl)
                 for p in chains for q in p[::max(len(p)//32,1)])
    pts = np.vstack(chains)
    mid = np.vstack([.5*(q[1:]+q[:-1]) for q in chains])
    def residual(p):
        return abs(np.hypot(p[:,0],p[:,1])-(a+(b-a)*p[:,2]/h)).max()
    radial = residual(pts)
    mid_radial = residual(mid)
    signed = abs(pts[:,1]-d).max()
    length = sum(np.linalg.norm(np.diff(p,axis=0),axis=1).sum() for p in chains)
    default_length = sum(e.Length() for e in edges)
    exact_length = sum(GCPnts_AbscissaPoint.Length_s(BRepAdaptor_Curve(e.wrapped),1e-11)
                       for e in edges)
    # Independent graph z(x) on the positive half, mirrored across x=0.
    slope = (b-a)/h
    def speed(x):
        return math.hypot(1.,x/(slope*math.hypot(x,d)))
    lo,hi = sorted(math.sqrt(max(r*r-d*d,0.)) for r in (a,b))
    integral = 2*quad(speed,lo,hi,epsabs=1e-11,epsrel=1e-12)[0]
    assert abs(integral-exact_length)<1e-8,(integral,exact_length)
    tol = 1e-7 if t==0 else max(1e-7,16*np.spacing(t))
    ok = (len(chains)==len(edges) and max(end,direct,radial,signed)<tol and
          rev<1e-4+tol and abs(length/exact_length-1)<1e-5)
    return dict(**r,end=end,occt_to_chain=rev,chain_to_occt=direct,radial=radial,
                plane=signed,mid_radial=mid_radial,occt_length=exact_length,length=length,
                default_length=default_length,integral=integral,
                tolerance=tol,ok=ok)


def main(n):
    raw = text(f"section{n}.log").splitlines()
    assert len(raw)==432
    records, checks, geometry = [], [], {}
    for line in raw:
        fields = line.split()
        a,b,h,t,yaw,index,d = map(float,fields[:7])
        rev,kind = fields[7:9]
        data = iter(fields[9:])
        def points(k):
            return np.array([float(next(data)) for _ in range(3*k)]).reshape(-1,3)
        p = points(int(next(data)))
        correct = kind==("rulings" if index==0 else "sampled")
        turns = 0
        if len(p):
            dx = np.diff(p[:,0])
            turns = min(sum(dx>0),sum(dx<0))
        count = sum((p[:,2]>=0)&(p[:,2]<=h))
        records.append([a,t,yaw,index,rev=="true",kind,len(p),count,turns,correct])
        if n>=231 and d:
            chains = [points(int(k)) for k in data]
            key = (a,b,h,d,t)
            if key in geometry:
                old = geometry[key]
                assert len(old)==len(chains) and all(np.array_equal(x,y) for x,y in zip(old,chains))
            else:
                geometry[key] = chains
                row = check(a,b,h,d,t,chains)
                checks.append(row)
                if not row["ok"]:
                    print(row,flush=True)
    assert len(checks)==(45 if n>=231 else 0)
    summary = dict(incorrect=sum(not r[-1] for r in records), discontinuous=sum(bool(r[-2]) for r in records),
                   failed=sum(not q["ok"] for q in checks))
    print(summary)
    data = dict(environment=environment(),summary=summary,checks=checks,
                columns="bottom translation yaw index reversed kind samples in_band backtracks correct".split(),
                rows=records)
    (OUT/f"section{n}.json").write_text(json.dumps(data,default=serialize,allow_nan=False)+"\n")
    return not any(summary.values())


if __name__=="__main__":
    raise SystemExit(int(not main(int(sys.argv[1]))))

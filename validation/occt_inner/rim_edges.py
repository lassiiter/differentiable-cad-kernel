"""Integrate horizontal torus sectors from the unmodified OCCT 3-D edge curves."""
import json
from pathlib import Path
import sys

import numpy as np
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.gp import gp_Pnt, gp_Vec

from models import environment,serialize
from rim import occt,sections,CASES


def measure(shape,count):
    # Input is an upright extrusion. No sketch data or fit parameters enter
    # the integration. The z component of (0, 0, z - z0) supplies the flux.
    faces = shape.Faces()
    caps = sorted((f.Center().z,f.Area()) for f in faces if f.geomType()=="PLANE")
    (z0,a0),(z1,a1) = caps
    volume = (z1-z0)*a1
    area = a0+a1
    nodes,weights = np.polynomial.legendre.leggauss(count)
    max_residual = 0.
    max_endpoint = 0.
    gap = 0.
    raw = np.zeros(2)
    for f in faces:
        if f.geomType()=="PLANE":
            continue
        if f.geomType()=="CYLINDER":
            area += f.Area()
            continue
        assert f.geomType()=="TORUS"
        torus = BRepAdaptor_Surface(f.wrapped).Torus()
        x,y,z = torus.Location().Coord()
        R,r = torus.MajorRadius(),torus.MinorRadius()
        sign = 1 if z>(z0+z1)/2 else -1
        assert abs(z+sign*r-(z1 if sign==1 else z0))<1e-6
        ref = f.Center()
        ray = np.arctan2(ref.y-y,ref.x-x)
        sides = []
        for e in f.Edges():
            if e.geomType()=="CIRCLE":
                continue
            assert e.geomType()=="BSPLINE"
            curve = BRepAdaptor_Curve(e.wrapped)
            spline = curve.BSpline()
            u,v = curve.FirstParameter(),curve.LastParameter()
            knots = [spline.Knot(i) for i in range(1,spline.NbKnots()+1)]
            spans = [u]+[k for k in knots if u<k<v]+[v]
            p,d = gp_Pnt(),gp_Vec()
            contribution = np.zeros(3)
            for lo,hi in zip(spans,spans[1:]):
                h = (hi-lo)/2
                for node,w in zip(nodes,weights):
                    curve.D1(lo+(1+node)*h,p,d)
                    dx,dy,dz = p.X()-x,p.Y()-y,p.Z()-z
                    rho = np.hypot(dx,dy)
                    dr = (dx*d.X()+dy*d.Y())/rho
                    # Tube angle measured from cylinder to cap. Integrate
                    # each boundary's longitude against the angle derivative.
                    minor = np.hypot(rho-R,dz)
                    max_residual = max(max_residual,abs(minor-r))
                    ds = sign*((rho-R)*d.Z()-dz*dr)/minor**2
                    angle = (np.arctan2(dy,dx)-ray+np.pi)%(2*np.pi)-np.pi
                    jac = r*(R+r*(rho-R)/minor)
                    flux = (z-z0+r*dz/minor)*dz/minor
                    contribution += w*h*ds*np.array([1.,jac*angle,jac*angle*flux])
            if contribution[0]<0:
                contribution *= -1
            # The parametric edge can end slightly short of its vertices.
            # Retain the raw interval. Fill only the missing polar-angle
            # interval by interpolating longitude to the projected vertex.
            before = contribution.copy()
            for t in (u,v):
                pt = np.array(curve.Value(t).Coord())
                vertex = min(e.Vertices(),key=lambda v:np.linalg.norm(pt-v.toTuple()))
                distance = np.linalg.norm(pt-vertex.toTuple())
                max_endpoint = max(distance,max_endpoint)
                assert distance <= BRep_Tool.Tolerance_s(vertex.wrapped)+1e-7
                dx,dy,dz = pt-[x,y,z]
                theta = np.arctan2(sign*dz,np.hypot(dx,dy)-R)
                ax,ay,_ = np.array(vertex.toTuple())-[x,y,z]
                a = (np.arctan2(dy,dx)-ray+np.pi)%(2*np.pi)-np.pi
                b = (np.arctan2(ay,ax)-ray+np.pi)%(2*np.pi)-np.pi
                at_cap = theta>np.pi/4
                target = np.pi/2 if at_cap else 0.
                gap = max(gap,abs(target-theta))
                assert gap<.01 and abs(b-a)<.01
                span = (target-theta)*(1 if at_cap else -1)
                for f0,w in zip((nodes+1)*.5,weights*.5):
                    phi = theta+f0*(target-theta)
                    area_rate = r*(R+r*np.cos(phi))*(a+f0*(b-a))
                    flux = (z-z0+sign*r*np.sin(phi))*sign*np.sin(phi)
                    contribution += w*span*np.array([1.,area_rate,area_rate*flux])
            assert abs(contribution[0]-np.pi/2)<1e-7
            sides.append((contribution,before))
        (left,l0),(right,r0) = sorted(sides,key=lambda a:a[0][1])
        _,a,v = right-left
        raw += (r0-l0)[[2,1]]-[v,a]
        assert 0<a<np.pi*(R+r)*r*np.pi/2
        area += a
        volume += v
    values = np.array([volume,area])
    return dict(values=values,raw=values+raw,residual=max_residual,gap_radians=gap,endpoint_mm=max_endpoint,
                tolerance_mm=max(BRep_Tool.Tolerance_s(v.wrapped) for v in shape.Vertices()))


def sample(x):
    shape = occt([x[0],x[1],0.])
    a,b = [measure(shape,n) for n in (8,16)]
    return dict(x=x,low=a,high=b,formula=sections(x),
                delta=abs(b["values"]-a["values"]),error=abs(b["values"]/sections(x)-1))


if __name__=="__main__":
    base,dest = [Path(f) for f in sys.argv[1:3]]
    direct = json.loads(base.read_text())
    data = dict(environment=environment(),cases={},exe=direct["exe"])
    assert data["environment"]==direct["environment"]
    for key,x in CASES.items():
        obs=direct["cases"][key]
        assert x==obs["x"]
        jac=np.array(obs["jac"])
        row=dict(nominal=sample(x),probes=[])
        for i,e in enumerate(np.eye(3)[:2]):
            last=None
            for h in (.04,.02,.01):
                pair=[sample(x-h*e),sample(x+h*e)]
                fd=(pair[1]["high"]["values"]-pair[0]["high"]["values"])/(2*h)
                q=dict(i=i,step=h,pair=pair,fd=fd)
                if last is not None:
                    estimate=(4*fd-last)/3
                    src,=[m for m in obs["probes"] if m["step"]==h and m["i"]==i]
                    q.update(refined=estimate,relative=abs(jac[:,i]/estimate-1),
                             reference=abs(estimate/src["refined"]["sections"]-1))
                row["probes"].append(q)
                last=fd
        row["ok"]=all(max(q["relative"])<.002 for q in row["probes"] if "relative" in q)
        data["cases"][key]=row
        print(key,row["ok"],row["nominal"],[max(q["reference"]) for q in row["probes"] if "reference" in q])
        dest.write_text(json.dumps(data,indent=2,allow_nan=False,default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))

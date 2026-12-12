"""Independent section integrals and OCCT comparisons for selected circular rims."""
from collections import Counter
import json
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

import numpy as np
import cadquery as cq

from arc_blend import CENTERS, POINTS, reference
from models import SCRATCH, serialize, environment
from operations import attempt
from occt_accuracy import properties
from panel_array import shell

CASES = {"base":[18.,4.,0.], "turn":[14.,2.,29.], "thick":[26.,5.,-51.]}
STEPS = (1.e-5,5.e-6)


def cross(a,b):
    return a[...,0]*b[...,1]-a[...,1]*b[...,0]


def sections(x,n=96):
    h,r,_ = x
    # Each horizontal section is bounded by the inward-offset circles.
    # Solve their adjacent intersections and use Green's theorem on the arcs.
    c = CENTERS
    prev = np.roll(c,1,axis=0)
    d = c-prev
    norm = np.linalg.norm(d,axis=1)
    axis = d/norm[:,None]
    normal = np.c_[-axis[:,1],axis[:,0]]
    orientation = np.sign(cross(d,POINTS-prev))
    u,w = np.polynomial.legendre.leggauss(n)
    phi = np.r_[0.,np.pi/2,(1+u)*np.pi/4]
    radius = np.linalg.norm(POINTS-c,axis=1)-r*(1-np.cos(phi[:,None]))
    a = np.roll(radius,1,axis=1)
    along = (a**2+norm**2-radius**2)/(2*norm)
    side = orientation*np.sqrt(a**2-along**2)
    start = prev+along[:,:,None]*axis+side[:,:,None]*normal
    end = np.roll(start,-1,axis=1)
    assert np.max(abs(start[0]-POINTS))<1e-12
    sweep = np.arctan2(cross(start-c,end-c),np.sum((start-c)*(end-c),axis=2))
    assert np.min(sweep)>0
    area = np.sum(cross(c,end-start)+radius**2*sweep,axis=1)/2
    length = np.sum(radius*sweep,axis=1)
    vol = (h-2*r)*area[0]+r*np.pi/2*np.dot(w,area[2:]*np.cos(phi[2:]))
    surface = 2*area[1]+(h-2*r)*length[0]+r*np.pi/2*np.dot(w,length[2:])
    return np.array([vol,surface])


def occt(x):
    h,r,angle = x
    p = reference([h])
    edges = [e for e in p.Edges() if e.geomType()=="CIRCLE"]
    assert len(edges)==12
    s = cq.Workplane("XY").newObject([p]).newObject(edges).fillet(float(r)).val()
    if angle:
        s = s.rotate((0,0,0),(1,0,0),float(angle))
    assert s.isValid() and len(s.Solids())==len(s.Shells())==1
    return s


def measure(v,faces):
    a,b,c = v[faces.T]
    normal = np.cross(b-a,c-a)
    return np.array([np.sum(normal*a)/6,np.sum(np.linalg.norm(normal,axis=1))/2])


def run(exe,x,folder,n):
    output = subprocess.run([exe,folder,str(n),*map(str,x),"grad"],text=True,
                            capture_output=True,check=True).stdout.splitlines()
    mesh = list(map(int,output[0].split()))
    with (folder/"rim.bin").open("rb") as f:
        count,nf = map(int,np.fromfile(f,"<u8",2))
        tri = np.fromfile(f,"<u4",nf*3).reshape(nf,3)
        v,replay,*moved = np.fromfile(f,"<f8").reshape(26,count,3)
    edges = np.vstack([tri[:,[0,1]],tri[:,[1,2]],tri[:,[2,0]]])
    ids = edges.astype(np.int64)@[1,count]
    assert len(np.unique(ids))==len(ids) and np.array_equal(np.sort(ids),np.sort(edges.astype(np.int64)@[count,1]))
    a,b,c = v[tri.T]
    minimum = np.linalg.norm(np.cross(b-a,c-a),axis=1).min()/2
    theory = sections(x)
    file = folder/"rim.step"
    s = cq.importers.importStep(str(file)).val()
    ref = occt(x)
    check = shell(ref,file)
    imp,ind = properties(s,1.),properties(ref,1.)
    metrics = measure(v,tri)
    report = dict(display=mesh,vertices=count,triangles=nf,min_area=minimum,
                  replay_max=np.max(abs(replay-v)),mesh=metrics,reference=ind,step=imp,
                  types=Counter(e.geomType() for e in s.Edges()),surfaces=Counter(f.geomType() for f in s.Faces()),
                  boundary=check,formula=theory,quadrature_error=abs(theory-sections(x,48)),
                  mesh_error=abs(metrics/theory-1),step_error=abs(imp["adaptive"][:2]/theory-1),
                  cuts=[s.cut(ref).Volume(),ref.cut(s).Volume()],probes=[])
    for h in STEPS:
        for i,eye in enumerate(np.eye(3)):
            data = []
            for sign in (-1,1):
                z = x+sign*h*eye
                fresh,frozen = moved[:2]
                del moved[:2]
                faces = np.fromfile(folder/f"{np.format_float_positional(h)}_{i}_{sign}.tri","<u4").reshape(nf,3)
                assert np.max(abs(fresh-v))<1e-3
                data.append(dict(x=z,fresh=measure(fresh,faces),frozen=measure(frozen,tri),formula=sections(z),
                                 changed=not np.array_equal(tri,faces)))
                if sign<0:
                    delta=fresh-frozen
                else:
                    d=((fresh-frozen)-delta)/(2*h)
            fd={k:(data[1][k]-data[0][k])/(2*h) for k in ("fresh","frozen","formula")}
            error=np.max(np.linalg.norm(d,axis=1))
            report["probes"].append(dict(step=h,i=i,pair=data,fd=fd,node_error=error,
                misses=int(np.sum(np.linalg.norm(d,axis=1)>1e-6)),
                relative=abs(fd["fresh"]-fd["formula"])/np.maximum(abs(fd["formula"]),[100.,10.])))
    report["geometry_ok"] = (mesh[2:]==[0,0] and minimum>1e-10 and check["ok"]
         and s.isValid() and len(s.Solids())==len(s.Shells())==1 and max(report["cuts"])<1e-6
         and report["surfaces"]==dict(TORUS=12,CYLINDER=6,PLANE=2)
         and report["types"]==dict(CIRCLE=24,BSPLINE=12,LINE=6)
         and max(report["step_error"])<1e-7 and max(report["mesh_error"])<.001)
    report["ok"] = report["geometry_ok"] and report["replay_max"]<1e-8 and all(
        q["node_error"]<1e-6 and max(q["relative"])<.002 for q in report["probes"])
    return report


if __name__=="__main__":
    dest,exe,n=Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3])
    data=dict(environment=environment(),exe=sha256(exe.read_bytes()).hexdigest(),segments=n,cases={})
    for key in sys.argv[4:] or CASES:
        x=np.array(CASES[key])
        row=attempt(lambda:run(exe,x,SCRATCH/dest.stem,n))
        row["x"]=x
        data["cases"][key]=row
        print(key,row["ok"],row.get("exception",""),row.get("geometry_ok"),row.get("formula"),
              row.get("step_error"),row.get("mesh_error"),[(q["node_error"],max(q["relative"])) for q in row.get("probes",[])])
        dest.write_text(json.dumps(data,default=serialize,allow_nan=False,indent=2)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))

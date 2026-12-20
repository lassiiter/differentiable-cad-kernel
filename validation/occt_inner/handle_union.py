"""Renderer high_handle fixture, using a separate OCCT union and a volume integral."""
from pathlib import Path
import json
import sys

import cadquery as cq
import solidgrad
import numpy as np
from scipy.integrate import quad

from arc_material import boundary
from models import environment, serialize
from operations import attempt

CASES = [
    (52.774246708206164,65.75318841946269,229.51839342704983,41.456396287686964,
     133.84642119720755,20.272968775473164,None),
    (45.66180324177957,53.88893272026188,156.37158073517628,30.92855731001256,
     84.95172738621875,14.200009372127358,15.968568012515982),
]


def shape(a,b,h,reach,length,gap,bend):
    profile = [(0,0),(a,0),(b,h),(b-3,h),(a-3,4),(0,4)]
    center = h-gap-length*.5
    outside = lambda z: a+(b-a)*z/h

    def foot(z):
        return (outside(z)+a-3+(b-a)*(z-4)/(h-4))*.5

    points = []
    for offset,sign in [(0,1),(6,-1)]:
        span = length*.5-offset
        chain = [(foot(center-span),center-span)]
        if bend is None:
            for t in np.linspace(-np.pi/2,np.pi/2,17):
                z = center+span*float(np.sin(t))
                chain.append((outside(z)+3+(reach-offset)*float(np.cos(t)),z))
        else:
            x = outside(center)+3+reach-bend
            for s in [-1,1]:
                z = center+s*(length*.5-bend)
                chain.extend((x+(bend-offset)*np.cos(t),z+s*(bend-offset)*np.sin(t))
                             for t in np.linspace(0,np.pi/2,9)[::s])
        chain.append((foot(center+span),center+span))
        points.extend(chain[::sign])

    def cone(r,s,d):
        return np.pi*d*(r*r+r*s+s*s)/3

    # Only the two six-mm stem ends contact the wall. Integrate circular
    # chords over the handle thickness, then subtract the inclined foot.
    def overlap(z):
        r = outside(z)
        return 5*np.sqrt(r*r-25)+r*r*np.arcsin(5/r)-10*foot(z)

    joined = sum(quad(overlap,z,z+6)[0] for z in (h-gap-length,h-gap-6))
    cross = sum(x*v-u*y for (x,y),(u,v) in zip(points,points[1:]+points[:1]))
    body = cone(a,b,h)-cone(a-3,b-3,h-4)
    return profile,points,[body,5*abs(cross),joined]


def run(x,n):
    profile,points,parts = shape(*x)
    plane = cq.Workplane("XZ")
    a = plane.polyline(profile).close().revolve(360,(0,0),(0,1)).val()
    b = cq.Workplane("XZ",origin=(0,5,0)).polyline(points).close().extrude(10).val()
    ref = a.fuse(b)
    targets = [a,b,ref]
    expected = [*parts[:2],parts[0]+parts[1]-parts[2]]
    assert all(q.isValid() and len(q.Solids())==1 and abs(q.Volume()/v-1)<1e-7
               for q,v in zip(targets,expected))
    m = solidgrad.Model()
    t = m.revolve(profile)
    g = m.extrude(points,(0,-10,0),origin=(0,5,0),x_dir=(1,0,0),y_dir=(0,0,1))

    def check(i,node):
        path = Path(f"target/occt_inner/handle{n}_{i}.step")
        m.compile(node).export_step([],path)
        q, = cq.importers.importStep(str(path)).vals()
        s = targets[i]
        valid = q.isValid() and len(q.Solids())==len(q.Shells())==1
        gaps = [boundary(u,v) for u,v in [(q,s),(s,q)]] if valid else []
        rel = q.Volume()/expected[i]-1
        area = q.Area()/s.Area()-1
        return dict(volume=q.Volume(),rel=rel,area_rel=area,valid=valid,gaps=gaps,
                    ok=valid and abs(rel)<1e-7 and abs(area)<1e-7 and
                    max(w["max_mm"] for w in gaps)<1e-6)

    checks = [attempt(lambda:check(i,node)) for i,node in enumerate((t,g,t.union(g)))]
    return dict(x=x,profile=profile,outline=points,integral=expected,
                occt=[q.Volume() for q in targets],checks=checks,ok=all(r["ok"] for r in checks))


if __name__=="__main__":
    n = sys.argv[1]
    rows = []
    for a,b,h,*rest in CASES:
        for factor in [1.,1.1]:
            r = run([a,b,h*factor,*rest],n)
            rows.append(r)
            print(r["occt"][-1],r["checks"][-1],flush=True)
    report = dict(environment=environment(),rows=rows)
    out = Path("docs/results/occt_inner/fixtures")/f"handles{n}.json"
    out.write_text(json.dumps(report,default=serialize,allow_nan=False,indent=2)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in rows)))

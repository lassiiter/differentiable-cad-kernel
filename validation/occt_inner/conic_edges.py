"""Direct OCCT edge comparison independent of shell proximity."""
import json
from pathlib import Path
from hashlib import sha256
import sys
import numpy as np
import cadquery as cq
from cone_wall import OUT, reference
from models import environment,serialize
from operations import attempt


def trace(row,path):
    assert sha256(path.read_bytes()).hexdigest()==row["sha"]
    a,b,w=row["a"],row["b"],row["w"]
    s,=cq.importers.importStep(str(path)).vals()
    assert s.isValid() and len(s.Solids())==len(s.Shells())==1
    # Collect precisely those edges lying on either vertical side plane
    # and running between two distinct heights, excluding the back wall.
    parts=[]
    for e in s.Edges():
        p,q=e.startPoint(),e.endPoint()
        if (min(p.x,q.x)>12.01 and abs(p.y-q.y)<1e-6 and
            abs(abs(p.y)-w)<1e-6 and abs(p.z-q.z)>1e-9):
            parts.append(e)
    assert parts
    points=np.array([e.positionAt(u).toTuple() for e in parts for u in np.linspace(0,1,33)])
    x,y,z=points.T
    residual=abs(np.hypot(x,y)-(a+(b-a)*z/40.)).max()
    band=abs(abs(y)-w).max()
    # Compare with both exact OCCT conic edges, irrespective of seam order.
    ref,_=reference(a,b,w)
    hyperbolas=[e for e in ref.Edges() if e.geomType()=="HYPERBOLA"]
    assert len(hyperbolas)==2
    comp=cq.Compound.makeCompound(parts)
    gap=max(cq.Vertex.makeVertex(*e.positionAt(u).toTuple()).distance(comp)
            for e in hyperbolas for u in np.linspace(0,1,33))
    return dict(curves=[e.geomType() for e in parts],samples=len(points),plane=band,
                radial=residual,reverse=gap,ok=max(residual,band,gap)<1e-7 and len(parts)==2)


def main(n):
    rows=json.loads((OUT/f"wall{n}.json").read_bytes())["rows"]
    data=[]
    for row in rows:
        i=row["index"]
        r=attempt(lambda:trace(row,Path(f"target/occt_inner/wall{n}/{i}.step")))
        data.append(dict(index=i,**r))
    (OUT/f"conic_edges{n}.json").write_text(json.dumps(dict(environment=environment(),rows=data),
                                                indent=2,default=serialize,allow_nan=False)+"\n")
    print(n,len(rows),sum(t["ok"] for t in data),data[0])
    return len(data)==36 and all(t["ok"] for t in data)


if __name__=="__main__":
    raise SystemExit(int(not main(int(sys.argv[1]))))

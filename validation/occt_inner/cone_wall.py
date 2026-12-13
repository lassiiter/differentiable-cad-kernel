"""Validate the same six-face shell with two different STEP writers."""
from collections import Counter
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path
import sys

import cadquery as cq
import numpy as np
from scipy.integrate import quad

from arc_material import boundary
from fixture_summary import text
from models import environment, serialize
from operations import attempt

OUT = Path("docs/results/occt_inner/fixtures")


@lru_cache(None)
def reference(a,b,w):
    s = cq.Solid.makeCone(a,b,40.).intersect(cq.Solid.makeBox(18.,2*w,6.,(12.,-w,17.)))
    assert s.isValid() and len(s.Solids())==1
    def area(z):
        r = a+(b-a)*z/40.
        return w*np.sqrt(r*r-w*w)+r*r*np.arcsin(w/r)-24*w
    exact = quad(area,17.,23.,epsabs=1e-11,epsrel=1e-12)[0]
    return s, exact


def inspect(path,a,b,w):
    ref,exact = reference(a,b,w)
    s, = cq.importers.importStep(str(path)).vals()
    valid = s.isValid() and len(s.Solids())==len(s.Shells())==1
    out = dict(valid=valid,solids=len(s.Solids()),shells=len(s.Shells()),faces=len(s.Faces()),
               edges=Counter(e.geomType() for e in s.Edges()),volume=s.Volume(),
               expected=ref.Volume(),integral=exact,ok=False)
    if valid:
        gaps = [boundary(x,y)["max_mm"] for x,y in ((s,ref),(ref,s))]
        out.update(gaps=gaps,rel=s.Volume()/exact-1,occt_rel=ref.Volume()/exact-1,
                   area_rel=s.Area()/ref.Area()-1)
        out["ok"] = max(gaps)<1e-6 and max(abs(out[k]) for k in ("rel","area_rel"))<1e-6
    return out


def main(n):
    rows = []
    for line in text(f"wall{n}.log").splitlines():
        i,a,b,w,k,flip = line.split()
        f = Path(f"target/occt_inner/wall{n}/{i}.step")
        row = attempt(lambda:inspect(f,float(a),float(b),float(w)))
        row.update(index=int(i),a=float(a),b=float(b),w=float(w),count=int(k),flip=flip=="true",
                   sha=sha256(f.read_bytes()).hexdigest())
        rows.append(row)
        print(i,row["ok"],row.get("valid"),row.get("rel"),row.get("exception","")[:90],flush=True)
    (OUT/f"wall{n}.json").write_text(json.dumps(dict(environment=environment(),rows=rows),
                                               default=serialize,indent=2,allow_nan=False)+"\n")
    return len(rows)==36 and all(t["ok"] for t in rows)


if __name__=="__main__":
    raise SystemExit(int(not main(int(sys.argv[1]))))

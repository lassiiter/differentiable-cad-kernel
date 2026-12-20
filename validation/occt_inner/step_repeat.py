"""Export exactly the same revolved wall repeatedly and separate byte and shape identity."""
from collections import Counter
from difflib import unified_diff
from hashlib import sha256
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad

from arc_material import boundary
from models import SCRATCH, environment, serialize
from tolerances import inspect

PARAMS = dict(base_radius=23.718281725899146, rim_radius=29.62640542979836,
              height=58.63850530525291, wall=3., floor=4.)


def profile(a,b,h,wall,floor):
    return [(0,0),(a,0),(b,h),(b-wall,h),(a-wall,floor),(0,floor)]


def compile_part():
    m = solidgrad.Model()
    params = [m.param(k,v,bounds=(v*.5,v*1.55)) for k,v in PARAMS.items()]
    return m.compile(m.revolve(profile(*params)))


def run(folder):
    part = compile_part()
    values = list(PARAMS.values())
    ref = cq.Workplane("XZ").polyline(profile(*values)).close().revolve(360.,(0,0),(0,1)).val()
    assert ref.isValid() and len(ref.Solids()) == len(ref.Shells()) == 1
    rows = {}
    series = []
    for i in range(32):
        path = folder/f"repeat{i}.step"
        part.export_step(values,path)
        raw = path.read_bytes()
        digest = sha256(raw).hexdigest()
        series.append(digest)
        if digest in rows:
            continue
        content = raw.decode("ascii").splitlines()
        if i == 0:
            base = content
        shape = cq.importers.importStep(str(path)).val()
        valid = shape.isValid() and len(shape.Solids()) == len(shape.Shells()) == 1
        row = dict(first=i, size=len(raw), valid=valid, ok=False,
                   diff=list(unified_diff(base,content,fromfile="repeat0",tofile=path.stem,n=0)))
        if valid:
            d = (shape.cut(ref).Volume()+ref.cut(shape).Volume())/ref.Volume()
            err = abs(shape.Volume()/ref.Volume()-1)
            fwd, rev = boundary(shape,ref), boundary(ref,shape)
            tol = inspect(shape)
            row.update(volume=shape.Volume(), volume_rel=err, symmetric_difference_rel=d,
                       to_ref=fwd, from_ref=rev, tolerance=tol,
                       ok=err<1e-9 and abs(d)<1e-9 and max(fwd["max_mm"],rev["max_mm"])<1e-6
                       and tol["max_mm"]<1e-5)
        rows[digest] = row
    return dict(environment=environment(), params=PARAMS, reference_volume=ref.Volume(),
                exports=series, counts=Counter(series), variants=rows,
                shape_ok=all(r["ok"] for r in rows.values()), bytes_ok=len(rows)==1)


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    root = SCRATCH/dest.stem
    root.mkdir(parents=True,exist_ok=True)
    out = run(root)
    dest.write_text(json.dumps(out,indent=2,default=serialize,allow_nan=False)+"\n",encoding="utf8")
    print(out["environment"]["sha256"]["_dcad.pyd"],len(out["counts"]),out["shape_ok"],out["bytes_ok"])
    raise SystemExit(int(not (out["shape_ok"] and out["bytes_ok"])))

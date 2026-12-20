"""Byte identity and OCCT accuracy are separate gates for revolved profiles."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad

from models import environment, SCRATCH, serialize
from operations import attempt, step_check

PROFILES = {
    "tube": [(4.,0.), (8.,0.), (8.,14.), (4.,14.)],
    "frustum": [(0.,0.), (12.,0.), (7.,14.), (0.,14.)],
    "shoulder": [(0.,0.), (8.,0.), (11.,16.), (9.,16.), (9.,19.), (0.,19.)],
    "cup": [(0.,0.), (9.,0.), (12.,18.), (10.,18.), (7.,2.), (0.,2.)],
}


def run(folder, points, angle):
    ref = cq.Workplane("XZ").polyline(points).close().revolve(angle,(0,0),(0,1)).val()
    assert ref.isValid() and len(ref.Solids()) == len(ref.Shells()) == 1
    m = solidgrad.Model()
    param = m.param("angle",angle)
    model = m.compile(m.revolve(points,angle_deg=param))
    hashes = []
    first = folder/"first.step"
    shape = attempt(lambda:step_check(model,[angle],first,ref))
    hashes.append(sha256(first.read_bytes()).hexdigest())
    for i in range(1,8):
        path = folder/f"repeat{i}.step"
        model.export_step([angle],path)
        hashes.append(sha256(path.read_bytes()).hexdigest())
    return dict(step=shape,counts=Counter(hashes), exports=hashes, bytes_ok=len(set(hashes))==1,
                ok=len(set(hashes))==1 and shape["ok"])


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    data = dict(environment=environment(),profiles=PROFILES,cases=[])
    for name, points in PROFILES.items():
        for angle in [360.,90.,227.5]:
            folder = SCRATCH/dest.stem/f"{name}_{angle}"
            folder.mkdir(exist_ok=True,parents=True)
            row = attempt(lambda:run(folder,points,angle))
            row.update(name=name,angle=angle)
            print(name,angle,len(row.get("counts",{})),row.get("step",{}).get("ok"),
                  row.get("exception",""),flush=True)
            data["cases"].append(row)
            dest.write_text(json.dumps(data,indent=2,default=serialize,allow_nan=False)+"\n")
    raise SystemExit(int(not all(q["ok"] for q in data["cases"])))

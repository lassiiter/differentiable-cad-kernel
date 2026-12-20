"""Renderer jar: independent CSG, underside topology, material motion and edits."""
from collections import Counter
from hashlib import sha256
import json
from math import pi
from pathlib import Path
import re
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from arc_material import boundary
from bore_grad import check_model, SCALE, LIMIT
from models import environment, SCRATCH, serialize
from operations import attempt, mesh_check, step_check


def build(rounded,cut):
    m = solidgrad.Model()
    h = m.param("height",105,bounds=(60,190))
    b = (m.sketch().rounded_rect(-45,-43,90,86,7).extrude(h-14)
         if rounded else m.cube(90,86,h-14).translate(-45,-43,0))
    b = b.union(m.cylinder(37,16).translate(0,0,h-16))
    if cut:
        b = b.difference(m.cylinder(34,h).translate(0,0,5))
    return m.compile(b)


def ref(rounded,cut,t):
    h = float(t[0])
    base = cq.Workplane("XY").box(90,86,h-14,centered=(True,True,False))
    if rounded:
        base = base.edges("|Z").fillet(7)
    result = base.val().fuse(cq.Solid.makeCylinder(37,16,(0,0,h-16)))
    if cut:
        result = result.cut(cq.Solid.makeCylinder(34,h,(0,0,5)))
    assert result.isValid() and len(result.Shells())==len(result.Solids())==1
    return result


def formula(rounded,cut,t):
    h = t[0]
    base = 90*86-(4-pi)*7**2*rounded
    circumference = 2*(90+86)-(8-2*pi)*7*rounded
    v0,v1,v2 = base*(h-14),pi*37**2*14,pi*34**2*(h-5)*cut
    volume = v0+v1-v2
    area = 2*base+perimeter(h,circumference,cut)
    cz = (v0*(h-14)+v1*(2*h-14)-v2*(h+5))/(2*volume)
    return torch.stack([volume,area,h*0,h*0,cz])


def perimeter(h,circumference,cut):
    return circumference*(h-14)+2*pi*(37*14+34*(h-5)*cut)


def underside(path):
    body = cq.importers.importStep(str(path)).val()
    floors = [q for q in body.Faces() if max(abs(q.BoundingBox().zmin),abs(q.BoundingBox().zmax))<1e-5]
    vertices = [v.Center().toTuple() for f in floors for v in f.Vertices()]
    radii = [np.hypot(x,y) for x,y,z in vertices]
    on_ring = sum(abs(r-34.)<1e-6 for r in radii)
    text = path.read_text()
    counts = Counter(re.findall(r"ORIENTED_EDGE\('[^']*',\s*\*,\s*\*,\s*#(\d+)",text))
    return dict(sha256=sha256(path.read_bytes()).hexdigest(),valid=body.isValid(),
                solids=len(body.Solids()),shells=len(body.Shells()),faces=len(body.Faces()),
                reported_volume=body.Volume(),bottom_faces=len(floors),bottom_vertices=len(vertices),
                bottom_at_bore_radius=on_ring,edge_uses=Counter(counts.values()),
                ok=len(floors)==1 and on_ring==0 and set(counts.values())=={2})


def check(p,rounded,cut,h,path,gradient):
    t = np.array([float(h)])
    s = ref(rounded,cut,t)
    row = dict(occt_volume=s.Volume(),reference_faces=len(s.Faces()),
               analytic=formula(rounded,cut,torch.tensor(t)).numpy())
    row["step"] = attempt(lambda:step_check(p,t,path,s))
    if "valid" in row["step"]:
        row["inspection"] = attempt(lambda:underside(path))
    if row["step"].get("valid"):
        a = cq.importers.importStep(str(path)).val()
        f,g = boundary(s,a),boundary(a,s)
        row["boundary"] = dict(to_native=f,to_ref=g,ok=max(f["max_mm"],g["max_mm"])<1e-6)
    if gradient:
        row["mesh"] = attempt(lambda:mesh_check(p,t,s))
        row["gradient"] = attempt(lambda:check_model(p,t,192,lambda z:ref(rounded,cut,z),
                                    lambda z:formula(rounded,cut,z),steps=(1e-4,5e-5)))
    row["ok"] = all(row.get(k,{}).get("ok") for k in
                    (["step","inspection","boundary"]+(["mesh","gradient"] if gradient else [])))
    return row


if __name__=="__main__":
    out = Path(sys.argv[1])
    gradient = "--gradient" in sys.argv
    report = dict(environment=environment(),gradient=gradient,scale=SCALE,limits=LIMIT,cases=[])
    for rounded in (False,True):
        for cut in (False,True):
            model = build(rounded,cut)
            for h in (105.,115.5):
                row = attempt(lambda:check(model,rounded,cut,h,SCRATCH/f"{out.stem}.step",gradient))
                row.update(rounded=rounded,cut=cut,height=h)
                report["cases"].append(row)
                print(rounded,cut,h,row["ok"],[row.get(k,{}).get("ok") for k in
                    ("step","inspection","boundary","mesh","gradient")],
                    row.get("exception",row.get("gradient",{}).get("exception",""))[:100],flush=True)
                out.write_text(json.dumps(report,indent=2,allow_nan=False,default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in report["cases"])))

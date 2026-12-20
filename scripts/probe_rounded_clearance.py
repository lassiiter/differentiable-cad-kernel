"""Near-tangent axial drills at a straight boundary of the planar cap."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

import cadquery as cq
import numpy as np
import solidgrad as dc
import solidgrad._solidgrad
from validate_box_fillets import expected

OFFSETS = (.5, .1, .001, .00001, 0., -.00001, -.0001, -.001, -.01, -.05, -.1, -.2, -.3, -.4, -.5, -1.)


def target(offset, width=10., r=2.5, b=1.):
    # Below the contact line the drilled column is shorter at both ends.
    # Integrate on the circular segment with x = xmin + penetration * t².
    d = max(0., -offset)
    nodes, w = np.polynomial.legendre.leggauss(64)
    t = (nodes+1.)*.5
    dx = d*t*t
    a = (d-dx)**2
    retreat = a/(r+np.sqrt(r*r-a))
    correction = 4*d*np.dot(w, t*retreat*np.sqrt(dx*(2*b-dx)))
    return expected([12., width, 8., r, 0., 0., 0., 0., 0.])["mm3"]-np.pi*b*b*8+correction


def describe(body, ref):
    volume = body.Volume(1e-10)
    return dict(valid=body.isValid() and len(body.Solids()) == 1, volume=volume,
                error_mm3=abs(volume-ref), faces=len(body.Faces()))


def case(offset, path, width):
    u = 3.5+offset
    m = dc.Model()
    stock = m.cube(12., width, 8.).fillet(2.5)
    drill = m.cylinder(m.param("b", 1.), 10., segments=48).translate(u, width/2, -1.)
    program = m.compile(stock.difference(drill))
    ref = target(offset, width)
    row = dict(offset=offset, expected=ref)
    try:
        block = cq.Workplane("XY").box(12, width, 8, centered=(False, False, False)).edges().fillet(2.5).val()
        row["occt"] = describe(block.cut(cq.Solid.makeCylinder(1, 10, (u, width/2, -1))), ref)
    except Exception as exc:
        row["occt"] = dict(error=repr(exc)[:450])
    try:
        row["capture"] = dict(vertices=program.capture([1.], circle_segments=48).num_vertices)
    except dc.CadBuildError as exc:
        row["capture"] = dict(refused=str(exc)[:450])
    try:
        row["step"] = describe(cq.importers.importStep(str(program.export_step([1.], path))).val(), ref)
    except dc.CadBuildError as exc:
        row["step"] = dict(refused=str(exc)[:450])
    except Exception as exc:
        row["step"] = dict(error=repr(exc)[:450])
    accepted = row["step"].get("valid") and row["step"]["error_mm3"] < 1e-8*ref and "vertices" in row["capture"]
    refused = all("refused" in row[k] for k in ("capture", "step"))
    row["ok"] = bool(accepted or (offset <= 0 and refused))
    return row


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("output", type=Path)
    p.add_argument("--wide", action="store_true")
    args = p.parse_args()
    data = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=[])
    if args.wide:
        data["width"] = 16.
    with tempfile.TemporaryDirectory() as folder:
        for offset in OFFSETS:
            r = case(offset, Path(folder)/"bore.step", data.get("width", 10.))
            print(offset, r["ok"], r["step"].get("error_mm3"), r["occt"].get("error_mm3"), flush=True)
            data["rows"].append(r)
            args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["rows"])))

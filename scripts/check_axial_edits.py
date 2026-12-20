"""Supplementary STEP placement checks after editing a previously captured model."""

import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import cadquery as cq
import numpy as np
from OCP.Bnd import Bnd_Box
from OCP.BRepBndLib import BRepBndLib

import solidgrad._solidgrad
from validate_axial_torus import cases, model, reference


def check(x, reverse, root):
    p = model(x, reverse)
    base = p.capture(x, circle_segments=32)
    R, r, h, ax, ay = x
    R, r, h = 1.03*R, 1.02*r, h + 0.05*r
    edited = (R, r, h, ax+3, ay-2)
    p.capture(edited, circle_segments=32, expected_signature=base.signature)
    path = p.export_step(edited, root / "edited.step")
    shape = cq.importers.importStep(str(path)).val()
    cap, = (face for face in shape.Faces() if face.geomType() == "PLANE")
    volume, center, radii = reference(edited)
    axis = -center / np.linalg.norm(center)
    d = math.sqrt((r-h)*(r+h))

    def support(q):
        # Max projection in a unit direction with axial component q.
        rho = math.sqrt(max(0, 1-q*q))
        return R*rho + (r if r*q <= h else h*q + d*rho)

    bounds = [-support(-q) for q in axis] + [support(q) for q in axis]
    box = Bnd_Box()
    BRepBndLib.AddOptimal_s(shape.wrapped, box, False, False)
    delta = float(np.max(np.abs(np.asarray(box.Get()) - bounds)))
    rings = sorted(e.radius() for e in cap.Edges() if e.geomType() == "CIRCLE" and e.IsClosed())
    area_error = abs(cap.Area() / (4*math.pi*R*d) - 1)
    volume_error = abs(shape.Volume(1e-9)/volume-1)
    center_error = float(np.linalg.norm(np.array(shape.Center().toTuple())-center))
    valid = shape.isValid() and len(shape.Solids()) == 1
    return dict(edited=edited, bounds_mm=delta, area_rel=area_error, valid=valid,
                volume_rel=volume_error, center_mm=center_error, radii=rings,
                ok=bool(valid and max(area_error, volume_error) < 1e-6
                        and max(delta, center_error) < 1e-5*r/2 and len(rings) == 2
                        and np.allclose(rings, radii, rtol=1e-6, atol=0)))


def run(output):
    rows = []
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        for x in cases(False):
            for reverse in (False, True):
                row = dict(x=x, reverse=reverse, ok=False)
                try:
                    row.update(check(x, reverse, Path(tmp)))
                except Exception as exc:
                    row.update(error=repr(exc))
                rows.append(row)
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=rows)
    output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(sum(r["ok"] for r in rows), "/", len(rows))
    return all(r["ok"] for r in rows)


if __name__ == "__main__":
    sys.exit(0 if run(Path(sys.argv[1])) else 1)

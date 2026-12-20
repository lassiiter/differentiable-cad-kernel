"""One-face axial subtraction, including both tool orientations and motion."""

import argparse
import hashlib
import importlib.metadata
import json
import math
from pathlib import Path
import random
import resource
import subprocess
import tempfile

import cadquery as cq
import numpy as np
from OCP.Bnd import Bnd_Box
from OCP.BRepBndLib import BRepBndLib

import solidgrad._solidgrad
import validate_axial_gradients as gradients
import validate_axial_torus as sections


def cases(held_out):
    if not held_out:
        yield from sections.cases(False)
        return
    rng = random.Random(608721)
    for _ in range(24):
        r = rng.uniform(0.4, 9)
        yield (r*rng.uniform(1.2, 7), r, r*rng.uniform(-0.86, 0.86),
               rng.uniform(-85, 85), rng.uniform(-85, 85))


def operands(x, above, occt=False):
    R, r, h, ax, ay = x
    size = 6*(R+r)
    if occt:
        ring = cq.Solid.makeTorus(R, r)
        cube = cq.Solid.makeBox(size, size, size)

        def pose(s):
            return s.rotate((0, 0, 0), (1, 0, 0), ax).rotate((0, 0, 0), (0, 1, 0), ay)
    else:
        m = solidgrad.Model()
        R, r, h, ax, ay = [m.param(name, v) for name, v in zip(("R", "r", "h", "ax", "ay"), x)]
        ring = m.torus(R, r)
        cube = m.cube(size, size, size)

        def pose(s):
            return s.rotate(ax, 0, 0).rotate(0, ay, 0)

    # h is measured along the outward tool normal. Offset the tool
    # laterally so its origin cannot stand in for the rim center.
    origin = (-0.37*size, -0.56*size, -h if above else h-size)
    box = cube.translate(origin) if occt else cube.translate(*origin)
    return (pose(ring), pose(box)) if occt else (m, pose(ring), pose(box))


def shape_metrics(shape, x, analytic):
    R, r, h = x[:3]
    volume, center, radii = analytic
    n = -center / np.linalg.norm(center)
    d = math.sqrt(r*r-h*h)

    def support(q):
        rho = math.sqrt(max(0, 1-q*q))
        return R*rho + (r if r*q <= -h else -h*q + d*rho)

    bounds = [-support(-q) for q in n] + [support(q) for q in n]
    box = Bnd_Box()
    BRepBndLib.AddOptimal_s(shape.wrapped, box, False, False)
    delta = float(np.max(np.abs(np.asarray(box.Get()) - bounds)))
    cap, = (face for face in shape.Faces() if face.geomType() == "PLANE")
    circles = sorted(e.radius() for e in cap.Edges() if e.geomType() == "CIRCLE" and e.IsClosed())
    normal = float(np.linalg.norm(np.array(cap.normalAt().toTuple())-n))
    vol_err = abs(shape.Volume(1e-9)/volume-1)
    ctr_err = float(np.linalg.norm(np.array(shape.Center().toTuple())-center))
    valid = shape.isValid() and len(shape.Solids()) == 1
    return dict(valid=valid, volume_rel=vol_err, center_mm=ctr_err, bounds_mm=delta,
                normal_abs=normal, radii=circles,
                ok=bool(valid and max(delta, ctr_err) < 1e-5*r/2 and vol_err < 1e-6
                        and normal < 1e-6 and len(circles) == 2
                        and np.allclose(circles, radii, rtol=1e-6, atol=0)))


def check(x, above, folder):
    R, r, h, ax, ay = x
    vol, center, radii = sections.reference((R, r, -h, ax, ay))
    analytic = vol, center if above else -center, radii
    m, ring, box = operands(x, above)
    p = m.compile(ring - box)
    row = sections.check_program(p, x, above, folder, analytic)
    row["above"] = row.pop("reverse")
    native_ok = row["ok"]
    row["ok"] = False
    try:
        ring_ref, tool_ref = operands(x, above, occt=True)
        row["occt"] = shape_metrics(ring_ref.cut(tool_ref), x, analytic)
    except Exception as exc:
        row["occt"] = dict(ok=False, error=repr(exc))
    if native_ok:
        try:
            shape = cq.importers.importStep(str(folder / "cut.step")).val()
            row["step"] = shape_metrics(shape, x, analytic)
            m, ring, box = operands(x, above)
            q = m.compile(ring.intersection(box))
            path = q.export_step(x, folder / "other.step")
            other = cq.importers.importStep(str(path)).val()
            total = shape.Volume(1e-9) + other.Volume(1e-9)
            row["partition_rel"] = abs(total/(2*math.pi**2*R*r*r)-1)
            row["grad"] = gradients.check_program(p, x, -1)
            row["ok"] = bool(row["step"]["ok"] and row["grad"]["ok"] and other.isValid()
                             and len(other.Solids()) == 1 and row["partition_rel"] < 1e-6)
        except Exception as exc:
            row["error"] = repr(exc)
    return row


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--held-out", action="store_true")
    args = parser.parse_args()
    rows = []
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  versions={k: importlib.metadata.version(k) for k in ("cadquery", "cadquery-ocp", "torch")},
                  held_out=args.held_out, rows=rows)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        for x in cases(args.held_out):
            for above in (False, True):
                rows.append(check(x, above, Path(tmp)))
                report["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print("dcad", sum(r["ok"] for r in rows), "OCCT", sum(r["occt"]["ok"] for r in rows), "of", len(rows))
    return all(r["ok"] for r in rows)


if __name__ == "__main__":
    raise SystemExit(int(not main()))

"""Check coaxial cylinder and torus trims against meridian moments and OCCT."""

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
import torch

import solidgrad._solidgrad
import validate_axial_gradients as gradients
import validate_axial_torus as sections


def cases(held, subtract=False):
    if not held:
        for scale in (.25, 1., 10.):
            for C in (3.23, 5., 6.5 if subtract else 6.25):
                yield 5*scale, 2*scale, C*scale, 0., 0., 0., 0.
        yield 5., 2., 4.6, 33., -24., .5, 17.
        return
    rng = random.Random(758091 if subtract else 204769)
    for _ in range(24):
        r = rng.uniform(.5, 8.)
        R = r*rng.uniform(1.4, 6.)
        yield (R, r, R + (-r if subtract else r)*rng.uniform(-.9, .8), rng.uniform(-80, 80),
               rng.uniform(-80, 80), r*rng.uniform(-.8, .8), rng.uniform(-150, 150))


def program(x, reverse, subtract=False):
    m = solidgrad.Model()
    R, r, C, ax, ay, shift, spin = [
        m.param(k, v) for k, v in zip(("R", "r", "C", "ax", "ay", "shift", "spin"), x)]
    height = 6*x[1]

    def pose(s):
        return s.rotate(ax, 0, 0).rotate(0, ay, 0)

    ring = pose(m.torus(R, r))
    if subtract:
        cyl = m.cylinder(C, height).translate(0, 0, -height/2)
        tool = cyl.rotate(180 if reverse else 0, 0, 0).translate(0, 0, shift)
        return m.compile(ring - pose(tool.rotate(0, 0, spin)))
    tool = pose(m.cylinder(C, height).translate(0, 0, shift-height/2).rotate(0, 0, spin))
    return m.compile(tool.intersection(ring) if reverse else ring.intersection(tool))


def occt(x, reverse, subtract=False):
    R, r, C, ax, ay, shift, spin = x

    def pose(s):
        return s.rotate((0, 0, 0), (1, 0, 0), ax).rotate((0, 0, 0), (0, 1, 0), ay)

    ring = pose(cq.Solid.makeTorus(R, r))
    cyl = cq.Solid.makeCylinder(C, 6*r, (0, 0, shift-3*r))
    if subtract and reverse:
        cyl = cyl.rotate((0, 0, shift), (1, 0, shift), 180)
    tool = pose(cyl.rotate((0, 0, 0), (0, 0, 1), spin))
    if subtract:
        return ring.cut(tool)
    return tool.intersect(ring) if reverse else ring.intersect(tool)


def reference(x, subtract=False):
    R, r, C = x[:3]
    u = C-R
    d = math.sqrt((r-u)*(r+u))
    if subtract:
        return 2*math.pi*(R*(r*r*math.acos(u/r) - u*d) + 2*d**3/3), d
    area = r*r*math.acos(-u/r) + u*d
    return 2*math.pi*(R*area - 2*d**3/3), d


def metrics(s, x, subtract=False):
    R, r, C, ax, ay = x[:5]
    volume, d = reference(x, subtract)
    a, b = math.radians(ax), math.radians(ay)
    axis = (math.cos(a)*math.sin(b), -math.sin(a), math.cos(a)*math.cos(b))

    def support(q):
        rho = math.sqrt(max(0, 1-q*q))
        if subtract:
            return R*rho+r if r*rho >= C-R else C*rho + d*abs(q)
        return R*rho+r if r*rho <= C-R else C*rho + d*abs(q)

    bounds = [support(q) for q in axis]
    box = Bnd_Box()
    BRepBndLib.AddOptimal_s(s.wrapped, box, False, False)
    delta = float(
        np.max(np.abs(np.asarray(box.Get()) - np.array([-v for v in bounds] + bounds))))
    vol_err = abs(s.Volume(1e-9)/volume - 1)
    ctr = float(np.linalg.norm(s.Center().toTuple()))
    cyls = [f for f in s.Faces() if f.geomType() == "CYLINDER"]
    # Different seam phases can split a closed rim into arcs in OCCT.
    length = sum(e.Length() for e in s.Edges() if e.geomType() == "CIRCLE"
                 and abs(e.radius()-C) <= 1e-6*C
                 and abs(abs(np.dot(axis, e.arcCenter().toTuple()))-d) < 1e-5*r/2)
    rim = abs(length/(4*math.pi*C)-1)
    area = abs(sum(f.Area() for f in cyls)/(4*math.pi*C*d)-1)
    valid = s.isValid() and len(s.Solids()) == 1
    extra = {}
    if subtract:
        errors = []
        for face in cyls:
            u0, u1, v0, v1 = face.uvBounds()
            normal, point = face.normalAt((u0+u1)/2, (v0+v1)/2)
            radial = np.array(point.toTuple())
            radial -= np.dot(radial, axis)*np.array(axis)
            errors.append(float(np.linalg.norm(np.array(normal.toTuple()) + radial/C)))
        extra["inward_error"] = max(errors, default=2.)
        valid = bool(valid and extra["inward_error"] < 1e-6)
    return dict(**extra, valid=valid, bounds_mm=delta, volume_rel=vol_err, center_mm=ctr,
                rim_length_rel=rim, cylinder_area_rel=area,
                ok=bool(valid and max(rim, area, vol_err) < 1e-6 and max(ctr, delta) < 1e-5*r/2))


def mesh_gradient(x, theta, v, f, count, subtract):
    a, b, c = v[f.long()].unbind(1)
    mesh = (a*torch.cross(b, c, dim=1)).sum()/6
    grad, = torch.autograd.grad(mesh, theta, retain_graph=True)
    R, r, C = theta[:3]
    assert len(v) % count == 0 and len(f) == 2*len(v)
    rows = len(v)//count-1
    # Signed first moment about the axis by the planar polygon formula.
    alpha = torch.acos((R-C)/r)
    if subtract:
        alpha = torch.acos((C-R)/r)
    angle = (0 if subtract else math.pi) + alpha*torch.linspace(-1., 1., rows+1, dtype=theta.dtype)
    rho, z = R+r*angle.cos(), r*angle.sin()
    cross = rho*z.roll(-1) - z*rho.roll(-1)
    moment = ((rho+rho.roll(-1))*cross).sum()/6
    ref = count*math.sin(2*math.pi/count)*moment
    exact, = torch.autograd.grad(ref, theta)
    _, d = reference(x, subtract)
    return gradients.max_abs(grad-exact), abs(grad[2].item()/((-4 if subtract else 4)*math.pi*x[2]*d)-1)


def check(x, reverse, folder, subtract=False):
    vol, _ = reference(x, subtract)
    p = program(x, reverse, subtract)
    row = sections.check_program(p, x, reverse, folder, (vol, np.zeros(3), [x[2], x[2]]))
    try:
        row["occt"] = metrics(occt(x, reverse, subtract), x, subtract)
    except Exception as exc:
        row["occt"] = dict(ok=False, error=repr(exc))
    if row["ok"]:
        row["ok"] = False
        try:
            solid = cq.importers.importStep(str(folder / "cut.step")).val()
            row["step"] = metrics(solid, x, subtract)
            if subtract:
                other = program(x, False)
                path = other.export_step(other.initial_theta(), folder / "other.step")
                complement = cq.importers.importStep(str(path)).val()
                total = solid.Volume(1e-9) + complement.Volume(1e-9)
                row["partition_rel"] = abs(total/(2*math.pi**2*x[0]*x[1]**2) - 1)
                if not complement.isValid() or row["partition_rel"] >= 1e-6:
                    raise ValueError("invalid volume partition")
            row["grad"] = gradients.check_program(p, x, subtract, volume_check=mesh_gradient)
            row["ok"] = row["step"]["ok"] and row["grad"]["ok"]
        except Exception as exc:
            row["error"] = repr(exc)
    return row


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--held-out", action="store_true")
    parser.add_argument("--subtract", action="store_true")
    args = parser.parse_args()
    rows = []
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  versions={k: importlib.metadata.version(k) for k in ("cadquery", "cadquery-ocp", "torch")},
                  held_out=args.held_out, rows=rows)
    if args.subtract:
        report.update(operation="difference", reverse_means="flip cylinder axis")
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        for x in cases(args.held_out, args.subtract):
            for reverse in (False, True):
                rows.append(check(x, reverse, Path(tmp), args.subtract))
                report["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print("dcad", sum(r["ok"] for r in rows), "OCCT", sum(r["occt"]["ok"] for r in rows), "of", len(rows))
    return all(r["ok"] for r in rows)


if __name__ == "__main__":
    raise SystemExit(int(not main()))

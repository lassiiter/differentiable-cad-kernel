"""Measure axis-preserving stretches using fresh OCCT solids and frozen mesh fields."""
import json
import sys
from pathlib import Path

import cadquery as cq
import solidgrad
import numpy as np
import torch

from geometry import samples, to_shell
from models import SCRATCH, UNITS, environment, exact, measure, serialize
from operations import LIMITS, SEGMENTS, STEPS, attempt, mesh_check, step_check
from trim_fields import check_model

OUT = Path("docs/results/occt_inner/fixtures")
NAMES = ["radius", "height", "radial", "axial", "shift", "yaw"]
KINDS = ["cylinder", "frustum", "expanding", "point", "revolved", "bore"]
CONFIGS = [(2, 1.3, .7), (1, .75, 1.55), (0, 1.1, 1.1)]
ORIGIN = (0., 0., 0.)


def program(kind, axis, initial):
    m = solidgrad.Model()
    r, h, s, t, u, yaw = [m.param(k, v) for k, v in zip(NAMES, initial)]
    if kind == "cylinder":
        part = m.cylinder(r, h)
    elif kind == "frustum":
        part = m.cone(r, 3., h)
    elif kind == "expanding":
        part = m.cone(3., r, h)
    elif kind == "point":
        part = m.cone(r, 0., h)
    elif kind == "revolved":
        part = m.revolve([(0., 0.), (r, 0.), (3., h), (0., h)])
    elif kind == "bore":
        part = m.cube(23., 20., h) - m.cylinder(r, h+2.).translate(11., 9., -1.)
    else:
        raise ValueError(kind)
    part = part.rotate(0., 0., yaw).translate(u, -2., 4.)
    if axis == 0:
        part = part.rotate(0., 90., 0.)
    if axis == 1:
        part = part.rotate(-90., 0., 0.)
    return m.compile(part.scale(*[t if i == axis else s for i in range(3)]))


def reference(kind, axis, values):
    r, h, s, t, u, yaw = map(float, values)
    if kind == "cylinder":
        p = cq.Solid.makeCylinder(s*r, t*h)
    elif kind == "bore":
        p = cq.Solid.makeBox(23*s, 20*s, t*h).cut(
            cq.Solid.makeCylinder(s*r, t*(h+2), (11*s, 9*s, -t)))
    else:
        lo, hi = (3., r) if kind == "expanding" else (r, 0. if kind == "point" else 3.)
        p = cq.Solid.makeCone(s*lo, s*hi, t*h)
    p = p.rotate(ORIGIN, (0, 0, 1), yaw).translate((u*s, -2*s, 4*t))
    if axis == 0:
        p = p.rotate(ORIGIN, (0, 1, 0), 90.)
    if axis == 1:
        p = p.rotate(ORIGIN, (1, 0, 0), -90.)
    assert p.isValid() and len(p.Solids()) == len(p.Shells()) == 1
    return p


def geometry(p, x, path, ref):
    step = step_check(p, x, path, ref)
    native = cq.Compound.makeCompound(cq.importers.importStep(str(path)).vals())
    step["boundary"] = [to_shell(samples(a), b) for a, b in ((ref, native), (native, ref))]
    step["ok"] &= max(q["max_mm"] for q in step["boundary"]) < 1e-5
    return step


def gradients(p, x, ref):
    base, jac = measure(p, x, SEGMENTS, True)
    comparisons = []
    for h in STEPS:
        for label, fn in [("rebuilt", lambda z: measure(p, z, SEGMENTS)),
                          ("occt", lambda z: exact(ref(z)))]:
            fd = np.array([(fn(x+d)-fn(x-d))/(2*h) for d in np.eye(len(x))*h]).T
            lim = LIMITS[label]
            ratio = abs(fd-jac)/(lim["atol"]*UNITS[:, None] + lim["rtol"]*abs(fd))
            comparisons.append(dict(label=label, step=h, fd=fd, maximum=ratio.max(),
                                    worst=np.unravel_index(ratio.argmax(), ratio.shape),
                                    ok=np.all(ratio <= 1.)))
    return dict(base=base, jac=jac, comparisons=comparisons, ok=all(r["ok"] for r in comparisons))


def controls():
    tests = []
    for label in ["ellipse", "tilted", "skew_cone", "sphere", "torus", "crossed"]:
        m = solidgrad.Model()
        a = m.param("axial", 1.7)
        part = m.cylinder(4., 10.)
        factors = (1., 1., a)
        if label == "ellipse":
            factors = (1., a, 1.)
        if label == "tilted":
            part = part.rotate(32., 0., 0.)
        if label == "skew_cone":
            part = m.cone(4., 2., 10.).rotate(0., 25., 0.)
        if label == "sphere":
            part = m.sphere(4.)
        if label == "torus":
            part = m.torus(9., 2.)
        if label == "crossed":
            part = part.union(m.cylinder(1., 12.).rotate(90., 0., 0.).translate(0., 6., 5.))
        p = m.compile(part.scale(*factors))
        try:
            p(torch.tensor([1.7], dtype=torch.float64))
            tests.append(dict(label=label, ok=False))
        except Exception as e:
            tests.append(dict(label=label, error=repr(e), ok="non-uniform scale" in str(e)))
    return tests


def run(version):
    rows = []
    doc = dict(environment=environment(), names=NAMES, segments=SEGMENTS, steps=STEPS,
               limits=LIMITS, controls=controls(), rows=rows)
    SCRATCH.mkdir(parents=True, exist_ok=True)
    print("controls", [(r["label"], r["ok"]) for r in doc["controls"]], flush=True)
    for kind in KINDS:
        for axis, s, t in CONFIGS:
            x = np.array([6., 14., s, t, 2.25, 19.])
            p = program(kind, axis, x)
            ref = lambda z: reference(kind, axis, z)
            shape = ref(x)
            path = SCRATCH / f"axial_{version}_{kind}_{axis}.step"
            row = dict(kind=kind, axis=axis, x=x, reference=exact(shape))
            row["step"] = attempt(lambda: geometry(p, x, path, shape))
            row["mesh"] = attempt(lambda: mesh_check(p, x, shape))
            row["moments"] = attempt(lambda: gradients(p, x, ref))
            row["fields"] = attempt(lambda: check_model(dict(x=x), SEGMENTS, "roundoff", p, NAMES,
                                                         steps=(1e-5, 5e-6)))
            failed = [k for k in ("step", "mesh", "moments", "fields") if not row[k]["ok"]]
            row.update(ok=not failed)
            print(kind, axis, failed, flush=True)
            rows.append(row)
            (OUT / f"axial_scale{version}.json").write_text(
                json.dumps(doc, default=serialize, allow_nan=False, indent=2)+"\n")
    return all(r["ok"] for r in rows + doc["controls"])


if __name__ == "__main__":
    raise SystemExit(int(not run(sys.argv[1])))

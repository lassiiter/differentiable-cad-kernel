"""Verify finite end motion, STEP and indexed replay at positive clearance."""

import argparse
import hashlib
from itertools import product
import json
import math
from pathlib import Path
import random
import tempfile

import cadquery as cq
from scipy.optimize import minimize_scalar
import torch

import solidgrad as dc
from probe_drill_span import cases
from probe_oblique_chords import rings
from validate_cross_drill import branches, topology
from validate_cross_motion import probe_directions
from probe_cross_drill_motion import measure, volume, vectors
from validate_oblique_motion import (
    DIRECTION, PARAMS, header, integral, oracle, step_measure, turned_oracle, undo_turn,
)

SEED = 678259
CONFIRM = 684903
NAMES = PARAMS + ("start", "finish")
MIX = DIRECTION + (-.35, .65)


def reaches(big, r, y, tilt):
    # Each fixed lateral section is a rectangle. Maximize its
    # axial support directly, independently of the dual bound.
    angle = math.radians(tilt)
    c, m = math.cos(angle), abs(math.sin(angle))

    def reach(a, b):
        def loss(t):
            u = y+r*math.sin(t)
            return -(a*math.sqrt(big*big-u*u)+b*r*math.cos(t))/c
        lo, hi = -math.pi/2, math.pi/2
        result = minimize_scalar(loss, method="bounded", bounds=(lo, hi), options=dict(xatol=1e-12))
        assert result.success
        return -min(result.fun, loss(lo), loss(hi))

    return reach(m, 1.), reach(1., m)


def margins(x):
    big, r, y, z, _, _, _, tilt, start, finish = x
    dz, dt = reaches(big, r, y, tilt)
    return [z-dz, 16.-z-dz, start-dt, finish-dt]


def target(x):
    assert min(margins(x)) > 0.
    return integral(x[0], x[1], x[2], x[7])


def configurations(reserved, *, confirm=False):
    if not reserved:
        for row in cases():
            if not row["name"].startswith("clip"):
                yield [5., 1.5, row["y"], row["z"], 19., 13., -2., row["tilt"],
                       row["half"], row["half"]], row["sign"], row["name"]
        return
    uniform = random.Random(CONFIRM if confirm else SEED).uniform
    for i in range(16):
        big, r = uniform(4.4, 5.4), uniform(1.1, 1.65)
        y = (-1)**(i//4)*uniform(.5, .85)*(big-r)
        tilt = (-1)**(i//8)*uniform(14., 33.)
        spin, pose, tx, gap = uniform(8., 72.), uniform(-55., 55.), uniform(-5., 5.), uniform(.02, .12)
        dz, dt = reaches(big, r, y, tilt)
        k = i % 4
        z = (dz+gap, 16.-dz-gap, 8., 8.)[k]
        yield [big, r, y, z, spin, pose, tx, tilt, dt+gap if k == 2 else 10.,
               dt+gap if k == 3 else 10.], (-1)**i, ("low", "high", "start", "finish")[k]


def model(x, sign, reserved):
    m = dc.Model()
    big, r, y, z, spin, pose, tx, tilt, start, finish = [
        m.param(k, v) for k, v in zip(NAMES, x, strict=True)]
    stock = m.cylinder(big, 16., segments=48)
    drill = m.cylinder(r, start+finish, segments=48).translate(0., 0., -start)
    tool = drill.rotate(0., sign*90.-tilt, spin).translate(0., y, z)
    part = (stock-tool).rotate(pose, 0., 0.).translate(tx, 0., 0.)
    return m.compile(part.rotate(0., 0., 37.) if reserved else part)


def local(shape, x, reserved):
    o = (0., 0., 0.)
    if reserved:
        shape = shape.rotate(o, (0., 0., 1.), -37.)
    return shape.translate((-x[6], 0., 0.)).rotate(o, (1., 0., 0.), -x[5])


def step(data, path, x, reserved):
    path.write_bytes(data)
    shape, = cq.importers.importStep(str(path)).vals()
    record = step_measure(shape, target(x)["volume"])
    record.update(shared=topology(data), sha256=hashlib.sha256(data).hexdigest(),
                  rings=branches(local(shape, x, reserved), x[2], x[1], tilt=x[7], stock=x[0], center=x[3]))
    record["ok"] &= record["shared"] and record["rings"]["ok"]
    return record


def reference(x, sign):
    big, r, y, z, _, _, _, tilt, start, finish = x
    c, s = math.cos(math.radians(tilt)), math.sin(math.radians(tilt))
    origin = (-sign*start*c, y, z-sign*start*s)
    tool = cq.Solid.makeCylinder(r, start+finish, origin, (sign*c, 0., sign*s))
    return step_measure(cq.Solid.makeCylinder(big, 16.).cut(tool), target(x)["volume"])


def run(row, path, reserved):
    x, sign, n = row["x"], row["sign"], row["segments"]
    row["margins"] = margins(x)
    row["target"] = target(x)
    if n == 24:
        try:
            row["occt"] = reference(x, sign)
        except Exception as exc:
            row["occt"] = dict(error=repr(exc)[:500])
    p = model(x, sign, reserved)
    t = p.initial_theta(dtype=torch.float64)
    if n == 24:
        try:
            p.export_step(t, path)
            row["direct"] = step(path.read_bytes(), path, x, reserved)
        except Exception as exc:
            row["direct"] = dict(error=repr(exc)[:500])

    def sample(u):
        return p.forward_with_normals(u, circle_segments=n, height_segments=1,
                                      mesh_dtype=t.dtype, retain_handle=True)

    v, f, m, a, _, meta = sample(t)
    handle = meta.handle
    row["mesh"] = measure(v.detach(), f, m.detach(), a)
    vertices = undo_turn(v.detach()) if reserved else v.detach()
    row["rings"] = rings(x[:8], vertices.numpy(), f.numpy())
    row["seeding"] = handle.analytical_seeding_stats()
    grad, = torch.autograd.grad(volume(v, f), t, retain_graph=True)
    row["rates"] = dict(zip(NAMES, grad.tolist(), strict=True))
    row["end_speed"] = [float(vectors(handle.forward_velocities_bytes(i)).abs().max()) for i in (8, 9)]
    row["steps"] = []
    mix = t.new_tensor(MIX)
    for i, u in enumerate((t.detach(), t.detach()+mix*1e-4)):
        try:
            h = sample(u)[-1].handle if i else handle
            row["steps"].append(step(h.export_step_bytes(), path, u.tolist(), reserved))
        except Exception as exc:
            row["steps"].append(dict(ok=False, error=repr(exc)[:300]))

    def motion(x, sign, v, velocity, direction):
        fn = turned_oracle if reserved else oracle
        return fn(x[:8], sign, v, velocity, direction[:8])

    probe_directions(row, t, (v, f, m, a), meta, sample, NAMES, mix, motion)
    # Shorten each tool end independently past true contact. A
    # capture with two complete rings must not replay either edit.
    row["clips"] = []
    for j in (8, 9):
        u = x.copy()
        u[j] -= row["margins"][j-6]+.01
        clip = dict(end=NAMES[j], margin=margins(u)[j-6])
        for key, fn in (("build", lambda: sample(t.new_tensor(u))),
                        ("frozen", lambda: handle.evaluate_frozen_f64_bytes(u)),
                        ("normal", lambda: handle.evaluate_frozen_normals_f64_bytes(u))):
            try:
                fn()
                clip[key] = "accepted"
            except Exception as exc:
                clip[key] = type(exc).__name__
                clip[key+"_detail"] = str(exc)[:220]
        row["clips"].append(clip)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--reserved", action="store_true")
    group.add_argument("--confirm", action="store_true")
    args = parser.parse_args()
    reserved = args.reserved or args.confirm
    seed = CONFIRM if args.confirm else SEED if reserved else None
    data = dict(**header(), cadquery=cq.__version__, seed=seed, rows=[])
    with tempfile.TemporaryDirectory() as work:
        for (i, (x, sign, name)), n in product(enumerate(configurations(reserved, confirm=args.confirm)), (24, 48)):
            row = dict(id=i, x=x, sign=sign, name=name, segments=n, ok=False)
            try:
                run(row, Path(work)/"finite.step", reserved)
            except Exception as exc:
                row["error"] = repr(exc)[:500]
            data["rows"].append(row)
            tmp = args.output.with_suffix(".tmp")
            tmp.write_text(json.dumps(data, separators=(",", ":"), allow_nan=False)+"\n")
            tmp.replace(args.output)
            print(i, n, name, row["ok"], row.get("error", ""), row.get("end_speed"),
                  [q["name"] for q in row.get("probes", []) if not q["ok"]], flush=True)

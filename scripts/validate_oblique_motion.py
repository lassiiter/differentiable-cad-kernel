"""Native derivatives of a full through-drill with moving inclination and stock."""

import argparse
from collections import Counter
import json
import math
from pathlib import Path
import random
import tempfile

import cadquery as cq
from scipy.integrate import quad
import torch

import solidgrad as dc
from probe_cross_drill import header, measure as step_measure
from probe_cross_drill_motion import measure, volume
from probe_oblique_drill import cases
from validate_cross_drill import topology
from validate_cross_motion import NAMES, MIXED, probe_directions

PARAMS = NAMES + ("tilt",)
DIRECTION = MIXED + (.9,)
SEED = 420681
CONFIRM = 965037


def configurations(reserved=False, *, confirm=False):
    if not (reserved or confirm):
        for q in cases():
            yield [5., 1.5, q["offset"], 8., 19., 13., -2., q["tilt"]], q["sign"]
        return
    draw = random.Random(CONFIRM if confirm else SEED).uniform
    for i in range(16):
        big, r = draw(4.4, 5.4), draw(1.1, 1.65)
        yield [big, r, (-1)**(i//2)*draw(.08, .75)*(big-r), draw(7.25, 8.75),
               draw(8., 72.), draw(-55., 55.), draw(-5., 5.), (-1)**(i//4)*draw(2., 32.)], (-1)**i


def model(x, sign, *, confirm=False):
    m = dc.Model()
    big, r, y, z, spin, pose, tx, tilt = [m.param(k, v) for k, v in zip(PARAMS, x, strict=True)]
    stock = m.cylinder(big, 16., segments=48)
    drill = m.cylinder(r, 20., segments=48).translate(0., 0., -10.)
    tool = drill.rotate(0., sign*90.-tilt, spin).translate(0., y, z)
    part = (stock-tool).rotate(pose, 0., 0.).translate(tx, 0., 0.)
    if confirm:
        part = part.rotate(0., 0., 37.)
    return m.compile(part)


def undo_turn(v):
    c, s = math.cos(math.radians(37.)), math.sin(math.radians(37.))
    a, b, h = v.T
    return torch.stack((c*a+s*b, c*b-s*a, h), dim=1)


def turned_oracle(x, sign, v, velocity, direction):
    return oracle(x, sign, undo_turn(v), undo_turn(velocity), direction)


def target(x):
    big, r, y, z, _, _, _, tilt = x
    c, s = math.cos(math.radians(tilt)), math.sin(math.radians(tilt))
    assert abs(y)+r < big and (big*abs(s)+r)/c < min(z, 16.-z) and (big+r*abs(s))/c < 10

    return integral(big, r, y, tilt)


def integral(big, r, y, tilt):
    """Remaining volume and slopes after verifying complete overlap."""
    c, s = math.cos(math.radians(tilt)), math.sin(math.radians(tilt))

    def chord(t):
        return math.sqrt(big**2-(y+r*math.sin(t))**2)

    removed = 4*r*r/c*quad(lambda t: math.cos(t)**2*chord(t), -math.pi/2, math.pi/2,
                          epsabs=1e-11, epsrel=1e-12)[0]
    return dict(volume=16*math.pi*big**2-removed,
                radius=-2*r/c*quad(chord, 0., math.tau, epsabs=1e-11, epsrel=1e-12)[0],
                tilt=-math.radians(removed)*s/c)


def oracle(x, sign, v, velocity, direction):
    big, r, y, z, spin, pose, tx, tilt = x
    db, dr, dy, dz, ds, dp, dt, da = direction
    c, s = math.cos(math.radians(pose)), math.sin(math.radians(pose))
    ct, st = math.cos(math.radians(tilt)), math.sin(math.radians(tilt))
    a, b, h = v.T
    u, w, l = a-tx, c*b+s*h, c*h-s*b
    height = (l-z)*ct-u*st
    mask = ((torch.hypot(u, w)-big).abs() < 1e-8) & ((torch.hypot(w-y, height)-r).abs() < 1e-8)
    u, w, l, height = u[mask], w[mask], l[mask], height[mask]
    ny, nz = (w-y)/r, height/r
    seam = torch.hypot(ny-math.sin(math.radians(spin)), nz+sign*math.cos(math.radians(spin))) < 1e-8
    rate = sign*math.radians(ds)*seam.to(v.dtype)
    dw, dh = dy+dr*ny-rate*r*nz, dr*nz+rate*r*ny
    du = (big*db-w*dw)/u
    dl = dz+(dh+du*st+math.radians(da)*((l-z)*st+u*ct))/ct
    angular = math.radians(dp)
    predicted = torch.stack((du+dt, c*dw-s*dl-angular*h[mask], s*dw+c*dl+angular*b[mask]), dim=1)
    return dict(trim=len(u), seams=int(seam.sum()), positive=int((u > 0.).sum()),
                error=float((velocity[mask]-predicted).abs().max()))


def run(row, path, *, confirm=False):
    x, sign, n = row["x"], row["sign"], row["segments"]
    p = model(x, sign, confirm=confirm)
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=n, height_segments=1,
                                      mesh_dtype=t.dtype, retain_handle=True)

    v, f, m, a, _, meta = sample(t)
    handle = meta.handle
    row["mesh"] = measure(v.detach(), f, m.detach(), a)
    row["seeding"] = handle.analytical_seeding_stats()
    row["target"] = target(x)
    grad, = torch.autograd.grad(volume(v, f), t, retain_graph=True)
    row["rates"] = dict(zip(PARAMS, grad.tolist(), strict=True))
    row["steps"] = []
    mix = t.new_tensor(DIRECTION)
    for u in (t.detach(), t.detach()+mix*1e-4):
        step = dict(ok=False)
        row["steps"].append(step)
        try:
            data = handle.export_step_bytes() if len(row["steps"]) == 1 else sample(u)[-1].handle.export_step_bytes()
            path.write_bytes(data)
            shape, = cq.importers.importStep(str(path)).vals()
            step.update(step_measure(shape, target(u.tolist())["volume"]))
            step["shared"] = topology(data)
            step["ok"] &= step["shared"]
        except Exception as exc:
            step["error"] = repr(exc)[:300]
    probe_directions(row, t, (v, f, m, a), meta, sample, PARAMS, mix, turned_oracle if confirm else oracle)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--reserved", action="store_true")
    group.add_argument("--confirm", action="store_true")
    args = parser.parse_args()
    data = dict(**header(), cadquery=cq.__version__, seed=CONFIRM if args.confirm else SEED if args.reserved else None, rows=[])
    with tempfile.TemporaryDirectory() as work:
        for i, (x, sign) in enumerate(configurations(args.reserved, confirm=args.confirm)):
            for n in (24, 48):
                row = dict(id=i, x=x, sign=sign, segments=n, ok=False)
                try:
                    run(row, Path(work)/"tilt.step", confirm=args.confirm)
                except Exception as exc:
                    row["error"] = repr(exc)[:500]
                data["rows"].append(row)
                tmp = args.output.with_suffix(".tmp")
                tmp.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
                tmp.replace(args.output)
                print(i, n, row["ok"], row.get("error", ""), dict(Counter(
                    q["name"] for q in row.get("probes", []) if not q["ok"])), flush=True)

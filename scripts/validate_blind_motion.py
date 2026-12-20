"""Single-opening blind drill geometry and material motion, including the floor."""

import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import tempfile
import random

import cadquery as cq
import numpy as np
import torch

import solidgrad as dc
from probe_blind_limits import depth_limit
from probe_blind_drill import cases, header, measure as step_measure
from probe_cross_drill_motion import measure, volume, vectors
from validate_cross_drill import branches, topology
from validate_cross_motion import probe_directions
from validate_finite_drill import local
from validate_oblique_motion import DIRECTION, PARAMS, integral, oracle, undo_turn

NAMES = PARAMS + ("floor", "entrance")
MIX = DIRECTION + (-.35, .65)


SEED = 705341


def configurations(reserved=False):
    if reserved:
        draw = random.Random(SEED).uniform
        for i in range(16):
            big, r = draw(4.6, 5.4), draw(1.15, 1.65)
            y = (-1)**(i//2)*draw(.1, .5)*(big-r)
            z, spin, pose, tx = draw(6.5, 9.5), draw(7., 68.), draw(-51., 51.), draw(-4., 4.)
            tilt = (-1)**(i//4)*draw(12., 30.)
            yield [big, r, y, z, spin, pose, tx, tilt, draw(-1.4, 1.4), draw(9., 12.)], (-1)**i
        return
    for state in cases():
        yield [5., 1.5, state["y"], 8., 19., 13., -2., state["tilt"], state["floor"], 10.], state["sign"]


def model(x, sign, reverse, turned=False, *, fixed=False, stock_rate=0., grid=False, pure=False):
    m = dc.Model()
    stock, r, y, z, spin, pose, tx, tilt, floor, entrance = [
        m.param(k, v) for k, v in zip(NAMES, x, strict=True)]
    bar = m.cylinder(stock, 16., segments=48)
    # The kernel samples in a world frame. Rotating only the operand
    # moves its seam. To rotate the grid, build in the opposite frame
    # and undo that rotation on the entire result.
    phase = m.param("phase", 0.) if pure else (y-x[2])*stock_rate
    if (stock_rate or pure) and not grid:
        bar = bar.rotate(0., 0., phase)
    tool = m.cylinder(r, entrance+floor, segments=48)
    tool = tool.translate(0., 0., -floor if reverse else -entrance)
    axis = -sign if reverse else sign
    tool = tool.rotate(0., axis*90.-tilt, spin).translate(0., y, z)
    if grid:
        tool = tool.rotate(0., 0., -phase)
    cut = bar.blind_drill(tool) if fixed else bar-tool
    if grid:
        cut = cut.rotate(0., 0., phase)
    part = cut.rotate(pose, 0., 0.).translate(tx, 0., 0.)
    return m.compile(part.rotate(0., 0., 37.) if turned else part)


def target(x):
    big, r, y, z, _, _, _, tilt, floor, entrance = x
    c, s = math.cos(math.radians(tilt)), abs(math.sin(math.radians(tilt)))
    assert (big*s+r)/c < min(z, 16.-z) and (big+r*s)/c < entrance
    assert abs(y)+r < big and abs(floor) < depth_limit(y, tilt, big, r)
    full = integral(big, r, y, tilt)
    return dict(volume=(16*math.pi*big**2+full["volume"])*.5-math.pi*r*r*floor,
                radius=.5*full["radius"]-2*math.pi*r*floor, floor=-math.pi*r*r,
                tilt=.5*full["tilt"])


def speeds(x, sign, v, velocity, direction, reverse, turned):
    if turned:
        v, velocity = undo_turn(v), undo_turn(velocity)
    axis = -sign if reverse else sign
    ref = oracle(x[:8], axis, v, velocity, direction[:8])
    _, r, y, z, _, pose, tx, tilt, floor, _ = x
    _, dr, dy, dz, ds, dp, dt, da, dl, _ = direction
    c, s = math.cos(math.radians(pose)), math.sin(math.radians(pose))
    ct, st = math.cos(math.radians(tilt)), math.sin(math.radians(tilt))
    a, b, h = v.T
    u, w, l = a-tx, c*b+s*h, c*h-s*b-z
    height = l*ct-u*st
    mask = (((u*ct+l*st)-sign*floor).abs() < 1e-8) & ((torch.hypot(w-y, height)-r).abs() < 1e-8)
    ny, nz = (w[mask]-y)/r, height[mask]/r
    # Every disk station follows tool spin. Its plane translates by
    # the signed station and rotates about -Y at the rate of tilt.
    rate = axis*math.radians(ds)
    dw, dh = dy+dr*ny-rate*r*nz, dr*nz+rate*r*ny
    du = sign*ct*dl-math.radians(da)*l[mask]-st*dh
    dl_world = dz+sign*st*dl+math.radians(da)*u[mask]+ct*dh
    angular = math.radians(dp)
    predicted = torch.stack((du+dt, c*dw-s*dl_world-angular*h[mask],
                             s*dw+c*dl_world+angular*b[mask]), dim=1)
    ref["disk"] = len(ny)
    ref["rim_error"] = ref["error"]
    ref["disk_error"] = float((velocity[mask]-predicted).abs().max())
    ref["error"] = max(ref["rim_error"], ref["disk_error"])
    return ref


def mesh_rings(x, sign, v, faces):
    big, r, offset, z, _, pose, tx, tilt, floor, _ = x
    a, b, h = v.T
    c, s = math.cos(math.radians(pose)), math.sin(math.radians(pose))
    ct, st = math.cos(math.radians(tilt)), math.sin(math.radians(tilt))
    u, y, l = a-tx, c*b+s*h, c*h-s*b-z
    w, station = l*ct-u*st, u*ct+l*st
    edges = Counter(tuple(sorted((i, j))) for tri in faces
                    for i, j in zip(tri, np.roll(tri, -1)))
    # Cap-to-rim samples may lie inside a stock face. Separate them
    # from both boundary loops and verify their stock support.
    interior = np.abs(l+z-8.) < 7.999999
    disk = np.hypot(u, y) < big-1e-6
    on_tool = np.abs(np.hypot(y-offset, w)-r) < 1e-8
    inside = interior & ~disk & ~on_tool
    result = dict(strip=dict(count=int(inside.sum()),
                             stock=float(np.abs(np.hypot(u[inside], y[inside])-big).max(initial=0.))))
    for name, mask in (("rim", ~disk & on_tool), ("disk", disk)):
        ids, = np.where(mask & interior)
        phase = np.arctan2(y[ids]-offset, w[ids])
        ids = ids[np.argsort(phase)]
        angles = np.sort(phase)
        step = np.diff(np.append(angles, angles[0]+math.tau))
        uses = [edges[tuple(sorted((i, j)))] for i, j in zip(ids, np.roll(ids, -1))]
        points = np.column_stack((u[ids], y[ids], w[ids]))
        mx, my, mw = ((points+np.roll(points, -1, axis=0))*.5).T
        ring = result[name] = dict(count=len(ids), shared=all(n == 2 for n in uses),
                                   min_step=float(step.min()), max_step=float(step.max()),
                                   drill=float(abs(np.hypot(y[ids]-offset, w[ids])-r).max()),
                                   sag=float(abs(np.hypot(my-offset, mw)-r).max()))
        if name == "rim":
            ring.update(entrance=bool(np.all(u[ids]*sign < 0.)),
                        stock=float(abs(np.hypot(u[ids], y[ids])-big).max()),
                        stock_sag=float(abs(np.hypot(mx, my)-big).max()))
        else:
            ring["plane"] = float(abs(station[ids]-sign*floor).max())
    return result


def inspect_step(data, path, x, sign, turned):
    path.write_bytes(data)
    shape, = cq.importers.importStep(str(path)).vals()
    rec = step_measure(shape, target(x)["volume"])
    shape = local(shape, x, turned)
    big, r, y, z, _, _, _, tilt, floor, _ = x
    rec.update(shared=topology(data), sha256=hashlib.sha256(data).hexdigest(),
               opening=branches(shape, y, r, tilt=tilt, stock=big, center=z, entrance=-sign))
    c, s = math.cos(math.radians(tilt)), math.sin(math.radians(tilt))
    center = np.array([sign*c*floor, y, z+sign*s*floor])
    disks = []
    for face in shape.Faces():
        if face.geomType() != "PLANE" or abs(face.normalAt().z) > .99:
            continue
        normal = np.array(face.normalAt().toTuple())
        disks.append(dict(area_rel=abs(face.Area()/(math.pi*r*r)-1.),
                          center_mm=float(np.linalg.norm(face.Center().toTuple()-center)),
                          normal=float(np.linalg.norm(normal+sign*np.array([c, 0., s]))),
                          circular=all(e.geomType() == "CIRCLE" for e in face.Edges())))
    rec["disks"] = disks
    rec["ok"] &= rec["shared"] and rec["opening"]["ok"] and len(disks) == 1 and disks[0]["circular"]
    return rec


def run(row, path, turned=False):
    x, sign, n, reverse = (row[k] for k in ("x", "sign", "segments", "reverse"))
    p = model(x, sign, reverse, turned)
    t = p.initial_theta(dtype=torch.float64)
    row["target"] = target(x)
    if n == 24:
        big, r, y, z, _, _, _, tilt, floor, entrance = x
        c, s = math.cos(math.radians(tilt)), math.sin(math.radians(tilt))
        origin = (-sign*c*entrance, y, z-sign*s*entrance)
        tool = cq.Solid.makeCylinder(r, entrance+floor, origin, (sign*c, 0., sign*s))
        row["occt"] = step_measure(cq.Solid.makeCylinder(big, 16.).cut(tool), row["target"]["volume"])
        p.export_step(t, path)
        row["direct"] = inspect_step(path.read_bytes(), path, x, sign, turned)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=n, height_segments=1,
                                      mesh_dtype=t.dtype, retain_handle=True)

    v, f, m, a, _, meta = sample(t)
    handle = meta.handle
    row["mesh"] = measure(v.detach(), f, m.detach(), a)
    vertices = undo_turn(v.detach()) if turned else v.detach()
    row["rings"] = mesh_rings(x, sign, vertices.numpy(), f.numpy())
    row["seeding"] = handle.analytical_seeding_stats()
    grad, = torch.autograd.grad(volume(v, f), t, retain_graph=True)
    row["rates"] = dict(zip(NAMES, grad.tolist(), strict=True))
    row["entrance_speed"] = float(vectors(handle.forward_velocities_bytes(9)).abs().max())
    mix = t.new_tensor(MIX)
    row["steps"] = []
    for i, u in enumerate((t.detach(), t.detach()+mix*1e-4)):
        try:
            h = sample(u)[-1].handle if i else handle
            row["steps"].append(inspect_step(h.export_step_bytes(), path, u.tolist(), sign, turned))
        except Exception as exc:
            row["steps"].append(dict(ok=False, error=repr(exc)[:300]))

    def motion(*args):
        return speeds(*args, reverse, turned)

    probe_directions(row, t, (v, f, m, a), meta, sample, NAMES, mix, motion, seams=1)


def main(inputs, seed):
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--reverse", action="store_true")
    parser.add_argument("--reserved", action="store_true")
    args = parser.parse_args()
    data = dict(**header(), cadquery=cq.__version__, seed=seed if args.reserved else None, rows=[])
    with tempfile.TemporaryDirectory() as work:
        for i, (x, sign) in enumerate(inputs(args.reserved)):
            for n in (24, 48):
                row = dict(id=i, x=x, sign=sign, segments=n, reverse=args.reverse, ok=False)
                try:
                    run(row, Path(work)/"drill.step", args.reserved)
                except Exception as exc:
                    row["error"] = repr(exc)[:500]
                data["rows"].append(row)
                tmp = args.output.with_suffix(".tmp")
                tmp.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
                tmp.replace(args.output)
                print(i, n, row["ok"], row.get("error", ""), dict(Counter(
                    q["name"] for q in row.get("probes", []) if not q["ok"])), flush=True)


if __name__ == "__main__":
    main(configurations, SEED)

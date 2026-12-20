"""Two openings on one cylinder. Compare both operation orders in mm and degrees."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import random
import tempfile

import cadquery as cq
import numpy as np
import torch

import solidgrad as dc
from probe_cross_drill import header, measure as step_measure
from probe_cross_drill_motion import measure, volume, vectors
from probe_separated_drills import cases
from validate_blind_motion import speeds
from validate_cross_drill import branches, topology
from validate_cross_motion import probe_directions
from validate_oblique_motion import integral, oracle

FIELDS = ("radius", "offset", "z", "spin", "tilt", "end", "entry", "angle")
NAMES = ("stock", "length", "pose", "tx") + tuple(f"{k}{i}" for i in range(2) for k in FIELDS)
MIX = (.4, -.6, .8, -.35, .25, -.55, .8, .6, -.7, .45, -.9, .82,
       -.32, .7, -.4, .9, .5, -.2, .6, -.3)
SEED = 731942
CONFIRM = 737425
ORIGIN = (0., 0., 0.)


def inputs(reserved=False, confirm=False):
    if not (reserved or confirm):
        for row in cases():
            if len(row["order"]) == 2:
                a, b = row["blind"]
                yield [5., 16., 0., 0., 1.25, .25, 4., 19., 0., .5 if a else 7., 7., 0.,
                       1., -.3, 12., 19., 0., -.7 if b else 7., 7., row["angle"]], row["order"]
        return
    u = random.Random(CONFIRM if confirm else SEED).uniform
    for j in range(4, 8) if confirm else range(12):
        x = [u(4.5, 5.5), u(15., 17.), (-1)**j*u(55., 75.) if confirm else u(-60., 60.), u(-4., 4.)]
        angle = u(-120., 120.)
        delta = (0., u(-5., 5.), u(15., 155.))[j//4]
        for i in range(2):
            x.extend([u(1.1, 1.4) if i == 0 else u(.8, 1.), u(-1., 1.),
                      u(3.5, 4.5) if i == 0 else x[1]-u(3.5, 4.5), u(4., 80.),
                      0. if j < 4 else u(-10., 10.), u(-1., 1.) if j & (1 << i) else 8.,
                      u(7., 9.), angle+i*delta])
        yield x, [0, 1]
        yield x, [1, 0]


def tool(x, i):
    return x[4+8*i:12+8*i]


def model(x, order):
    m = dc.Model()
    params = [m.param(k, v) for k, v in zip(NAMES, x, strict=True)]
    big, length, pose, tx = params[:4]
    stock = m.cylinder(big, length, segments=48)
    for i in order:
        r, y, z, spin, tilt, end, entry, angle = tool(params, i)
        cut = m.cylinder(r, entry+end, segments=48).translate(0., 0., -entry)
        cut = cut.rotate(0., 90.-tilt, spin).translate(0., y, z)
        stock = stock-cut.rotate(0., 0., angle)
    return m.compile(stock.rotate(pose, 0., 0.).translate(tx, 0., 0.))


def trig(degrees):
    return math.cos(math.radians(degrees)), math.sin(math.radians(degrees))


def target(x):
    big, length = x[:2]
    stock = math.pi*big**2
    result, rates = length*stock, {"length": stock}
    for i in range(2):
        r, y, z, _, tilt, end, entry, _ = tool(x, i)
        c, s = trig(tilt)
        assert abs(y)+r < big and (big*abs(s)+r)/c < min(z, length-z, abs(z-length/2))
        assert (big+r*abs(s))/c < entry
        blind = end < big
        if blind:
            assert math.hypot(abs(end)*c+r*abs(s), abs(y)+r) < big
        else:
            assert (big+r*abs(s))/c < end
        full = integral(big, r, y, tilt)
        scale = .5 if blind else 1.
        depth = end if blind else 0.
        result -= scale*(16*stock-full["volume"])+math.pi*r*r*depth
        rates[f"radius{i}"] = scale*full["radius"]-2*math.pi*r*depth
        rates[f"end{i}"] = -math.pi*r*r if blind else 0.
        rates[f"tilt{i}"] = scale*full["tilt"]
    return dict(volume=result, rates=rates)


def external(x, order):
    stock = cq.Solid.makeCylinder(*x[:2])
    for i in order:
        r, y, z, _, tilt, end, entry, angle = tool(x, i)
        c, s = trig(tilt)
        cut = cq.Solid.makeCylinder(r, entry+end, (-c*entry, y, z-s*entry), (c, 0., s))
        stock = stock.cut(cut.rotate(ORIGIN, (0., 0., 1.), angle))
    return step_measure(stock, target(x)["volume"])


def motion(x, sign, v, velocity, direction):
    # Remove the rigid output motion and each feature's own azimuth.
    # The remaining rim and floor velocities use independent closed forms.
    big, length, pose, tx = x[:4]
    db, dl, dp, dt = direction[:4]
    c, s = trig(pose)
    a, b, h = v.T
    da, db_world, dh = velocity.T
    u, w, height = a-tx, c*b+s*h, c*h-s*b
    du = da-dt
    dw = c*db_world+s*dh+math.radians(dp)*height
    dz = c*dh-s*db_world-math.radians(dp)*w
    mid = ((height-.5*length).abs() < 1e-8) & ((torch.hypot(u, w)-big).abs() < 1e-8)
    fixed = torch.stack([du-db*u/big, dw-db*w/big, dz-.5*dl], dim=1)
    divider = float(fixed[mid].abs().max()) if mid.any() else None
    refs = []
    for i in range(2):
        def params(values):
            r, y, z, spin, tilt, end, entry, _ = tool(values, i)
            return [values[0], r, y, z, spin, 0., 0., tilt, end, entry]

        c, s = trig(tool(x, i)[7])
        rate = math.radians(tool(direction, i)[7])
        xx, yy = c*u+s*w, c*w-s*u
        points = torch.stack([xx, yy, height], dim=1)
        speed = torch.stack([c*du+s*dw+rate*yy, c*dw-s*du-rate*xx, dz], dim=1)
        p, d = params(x), params(direction)
        if p[8] < big:
            refs.append(speeds(p, 1, points, speed, d, False, False))
        else:
            refs.append(oracle(p[:8], 1, points, speed, d[:8]))
    return dict(features=refs, divider=divider, seams=sum(r["seams"] for r in refs),
                error=max(divider or 0., *(r["error"] for r in refs)))


def inspect(data, path, x):
    path.write_bytes(data)
    shape, = cq.importers.importStep(str(path)).vals()
    rec = step_measure(shape, target(x)["volume"])
    big, length, pose, tx = x[:4]
    shape = shape.translate((-tx, 0., 0.)).rotate(ORIGIN, (1., 0., 0.), -pose)
    rec.update(shared=topology(data, 2), sha256=hashlib.sha256(data).hexdigest(), openings=[])
    planes = [f for f in shape.Faces() if f.geomType() == "PLANE"]
    expected = [(big, [0., 0., 0.], [0., 0., -1.]), (big, [0., 0., length], [0., 0., 1.])]
    radii = set()
    for face in shape.Faces():
        if face.geomType() == "CYLINDER":
            radii.add(round(face._geomAdaptor().Cylinder().Radius(), 8))
    for i in range(2):
        r, y, z, _, tilt, end, _, angle = tool(x, i)
        rec["openings"].append(branches(shape, y, r, angle, tilt=tilt, stock=big, center=z,
                                        entrance=-1 if end < big else None, select_radius=True))
        if end < big:
            c, s = trig(tilt)
            a, b = trig(angle)
            expected.append((r, [a*c*end-b*y, b*c*end+a*y, z+s*end], [-a*c, -b*c, -s]))
    rec["radii"] = sorted(radii)
    rec["planes"] = []
    for r, center, normal in expected:
        f = min(planes, key=lambda p: np.linalg.norm(p.Center().toTuple()-np.array(center)))
        rec["planes"].append(dict(center=float(np.linalg.norm(f.Center().toTuple()-np.array(center))),
                                  normal=float(np.linalg.norm(f.normalAt().toTuple()-np.array(normal))),
                                  area=abs(f.Area()/(math.pi*r*r)-1.),
                                  circles=all(e.geomType() == "CIRCLE" for e in f.Edges())))
    rec["ok"] &= (rec["shared"] and all(q["ok"] for q in rec["openings"])
                  and len(planes) == len(expected) and len(radii) == 3
                  and radii == {round(r, 8) for r in (big, x[4], x[12])}
                  and all(q["circles"] and max(q["area"], q["normal"], q["center"]) < 1e-7
                          for q in rec["planes"]))
    return rec


def run(row, path):
    x, order, n = row["x"], row["order"], row["segments"]
    ref = row["target"] = target(x)
    p = model(x, order)
    t = p.initial_theta(dtype=torch.float64)
    assert t.tolist() == x
    if n == 24:
        row["occt"] = external(x, order)
        p.export_step(t, path)
        row["direct"] = inspect(path.read_bytes(), path, x)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=n, height_segments=1,
                                      mesh_dtype=t.dtype, retain_handle=True)

    v, f, m, a, _, meta = sample(t)
    handle = meta.handle
    row["mesh"] = measure(v.detach(), f, m.detach(), a)
    row["seeding"] = handle.analytical_seeding_stats()
    grad, = torch.autograd.grad(volume(v, f), t, retain_graph=True)
    rates = row["rates"] = dict(zip(NAMES, grad.tolist(), strict=True))
    row["clear"] = {k: float(vectors(handle.forward_velocities_bytes(j)).abs().max())
                    for j, k in enumerate(NAMES) if k.startswith("entry") or ref["rates"].get(k) == 0.
                    and k.startswith("end")}
    mix = t.new_tensor(MIX)
    row["steps"] = []
    for i, u in enumerate((t.detach(), t.detach()+mix*1e-4)):
        try:
            h = sample(u)[-1].handle if i else handle
            row["steps"].append(inspect(h.export_step_bytes(), path, u.tolist()))
        except Exception as exc:
            row["steps"].append(dict(ok=False, error=repr(exc)[:300]))
    counts = [1 if tool(x, i)[5] < x[0] else 2 for i in range(2)]
    probe_directions(row, t, (v, f, m, a), meta, sample, NAMES, mix, motion, seams=sum(counts))
    row["ok"] &= (all(row[k]["ok"] for k in ("occt", "direct") if k in row)
                  and all([r["seams"] for r in q["reference"]["features"]] == counts
                          and q["reference"]["divider"] is not None for q in row["probes"])
                  and abs(row["mesh"]["signed_mm3"]/ref["volume"]-1.) < .01
                  and max(row["clear"].values()) < 1e-10
                  and all(abs(rates[k]/v-1) < .01 if v else abs(rates[k]) < 1e-4
                          for k, v in ref["rates"].items()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    draw = parser.add_mutually_exclusive_group()
    draw.add_argument("--reserved", action="store_true")
    draw.add_argument("--confirm", action="store_true")
    parser.add_argument("--ids", type=int, nargs="+")
    args = parser.parse_args()
    result = dict(**header(), cadquery=cq.__version__, seed=CONFIRM if args.confirm else SEED if args.reserved else None, rows=[])
    with tempfile.TemporaryDirectory() as folder:
        for j, (x, order) in enumerate(inputs(args.reserved, args.confirm)):
            if args.ids and j not in args.ids:
                continue
            for resolution in (24, 48):
                item = dict(id=j, x=x, order=order, sign=1, segments=resolution, ok=False)
                try:
                    run(item, Path(folder)/"stock.step")
                except Exception as exc:
                    item["error"] = repr(exc)[:300]
                result["rows"].append(item)
                print(j, resolution, item["ok"], item.get("error", ""),
                      sum(q["ok"] for q in item.get("probes", [])), flush=True)
                args.output.write_text(json.dumps(result, allow_nan=False, separators=(",", ":"))+"\n")

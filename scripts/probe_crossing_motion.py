"""Trace outer material seams and the mutual trim of crossing through drills."""

import argparse
import json
import math
from pathlib import Path

import resource

import torch
from scipy.integrate import quad

from probe_cross_drill import dc, header
from probe_cross_drill_motion import volume
from probe_drill_crossings import angle_study, cases, reference, seams
from time_separated_drills import measure as time_capture
from validate_cross_drill import topology
from validate_cross_motion import analytical, measure, probe_directions, valid
from validate_oblique_motion import oracle

NAMES = ("r0", "z0", "spin0", "r1", "z1", "spin1")
MIX = (.3, -.4, .7, -.5, .6, -.8)


def slope(r, other, d, angle=90.):
    sine = abs(math.sin(math.radians(angle)))
    # Integrate material length along generators of the changing cutter.
    def length(phi):
        z = r*math.sin(phi)
        half = math.sqrt(25.-(r*math.cos(phi))**2)
        return -2*r*(half-math.sqrt(max(0., other**2-(z-d)**2))/sine)
    knots = [math.asin(h/r) for h in (d-other, d+other) if abs(h) < r]
    return 2*quad(length, -math.pi/2, math.pi/2, points=knots, epsabs=1e-11, epsrel=1e-12)[0]


def motion(x, sign, v, velocity, d):
    refs, masks, residuals, lateral = [], [], [], []
    angle, rate = (math.radians(x[6]), math.radians(d[6])) if len(x) == 7 else (math.pi/2, 0.)
    c, s = (0., 1.) if angle == math.pi/2 else (math.cos(angle), math.sin(angle))
    for i in range(2):
        r, h, spin = x[3*i:3*i+3]
        dr, dh, ds = d[3*i:3*i+3]
        def undo(p):
            u, w, z = p.T
            return torch.stack((c*u+s*w, c*w-s*u, z), 1) if i else p
        pos, speed = undo(v), undo(velocity)
        if i:
            speed[:, 0] += rate*pos[:, 1]
            speed[:, 1] -= rate*pos[:, 0]
        lateral.append((pos[:, 1], speed[:, 1]))
        frame = [5., r, 0., h, spin, 0., 0., 0.]
        delta = [0., dr, 0., dh, ds, 0., 0., 0.]
        refs.append(oracle(frame, sign, pos, speed, delta))
        y, z = pos[:, 1], pos[:, 2]-h
        masks.append((torch.hypot(y, z)-r).abs() < 1e-8)
        residuals.append((y*speed[:, 1]+z*(speed[:, 2]-dh))/r-dr)
    mask = masks[0] & masks[1]
    err = max((float(q[mask].abs().max()) for q in residuals), default=0.) if mask.any() else 0.
    r0, z0, _, r1, z1, _ = x[:6]
    single = abs(r0-r1) < z1-z0 < r0+r1
    phase = 0.
    if single and mask.any():
        # Lower and upper generators move independently. The two
        # half-chords vanish at opposite ends of the overlap.
        f = (v[mask, 2]-(z1-r1))/(z0+r0-z1+r1)
        dz = f*(d[1]+d[0])+(1-f)*(d[4]-d[3])
        phase = float((velocity[mask, 2]-dz).abs().max())
        for coordinate, derivative in lateral:
            turning = coordinate.abs() < 1e-9
            phase = max(phase, float(derivative[mask & turning].abs().max()))
    if bool(mask.any()) != (z1-z0 < r0+r1):
        raise ValueError("incorrect mutual trim occupancy")
    return dict(phase_error=phase, features=refs, seams=sum(q["seams"] for q in refs), mutual=int(mask.sum()),
                support_error=err, error=max(err, phase, *(q["error"] for q in refs)))


def model(row):
    d = row["distance"]
    m = dc.Model()
    a, b = row["radii"]
    u, w = row["spins"]
    x = row["x"] = [a, 8.-d/2, u, b, 8.+d/2, w]
    names = NAMES
    if "angle" in row:
        x.append(row["angle"])
        names += ("angle",)
    params = [m.param(k, v) for k, v in zip(names, x, strict=True)]
    angle = params[6] if len(x) > 6 else 90.
    stock = m.cylinder(5., 16., segments=48)
    for i in row["order"]:
        r, h, spin = params[3*i:3*i+3]
        tool = m.cylinder(r, 14., segments=48).translate(0., 0., -7.).rotate(0., 90., spin)
        stock = stock-tool.translate(0., 0., h).rotate(0., 0., angle if i else 0.)
    return m.compile(stock)


def run(row):
    p = model(row)
    x, d = row["x"], row["distance"]
    t = p.initial_theta(dtype=torch.float64)
    angle = row.get("angle", 90.)
    row["target"] = [slope(x[0], x[3], d, angle), slope(x[3], x[0], d, angle)]

    def sample(u):
        return p.forward_with_normals(u, circle_segments=row["segments"], height_segments=row.get("height_rows", 1),
                                      mesh_dtype=t.dtype, retain_handle=True)
    v, f, n, a, _, meta = sample(t)
    row["seeding"] = meta.handle.analytical_seeding_stats()
    row["mesh"] = measure(v.detach(), f, n.detach(), a)
    row["valid"] = valid(row["mesh"]) and analytical(row["seeding"])
    rates, = torch.autograd.grad(volume(v, f), t, retain_graph=True)
    row["rates"] = rates.tolist()
    try:
        data = meta.handle.export_step_bytes()
        row["shared"] = [i for i in range(5) if topology(data, i)]
    except Exception as exc:
        row["step_error"] = repr(exc)[:300]
    row.update(sign=1, steps=[])
    names, mix = NAMES, MIX
    if "angle" in row:
        names, mix = NAMES+("angle",), MIX+(.9,)
        overlap = reference(d, x[0], x[3], angle)["overlap"]
        row["angle_target"] = -math.radians(overlap)/math.tan(math.radians(angle))
        row["angle_error"] = abs(row["rates"][6]-row["angle_target"])
    probe_directions(row, t, (v, f, n, a), meta, sample, names, t.new_tensor(mix), motion, seams=4)
    row["ok"] &= row.get("angle_error", 0.) < .001
    row["slope_errors"] = [abs(row["rates"][3*i]/q-1.) for i, q in enumerate(row["target"])]
    row["ok"] &= row.get("shared") == [seams(row)] and max(row["slope_errors"]) < .01


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--segments", type=int, default=48)
    parser.add_argument("--sample", action="store_true")
    parser.add_argument("--time", action="store_true")
    parser.add_argument("--angles", action="store_true")
    parser.add_argument("--angle-seed", type=int, default=772091)
    parser.add_argument("--height-rows", type=int, default=1)
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    specs = list(angle_study(args.sample, args.angle_seed) if args.angles else cases(args.sample))
    if args.height_rows != 1:
        for spec in specs:
            spec["height_rows"] = args.height_rows
    if args.time:
        programs = [(r, model(r)) for r in specs]
        data.update(first=[time_capture(*p) for p in programs],
                    rows=[dict(repeat=j, **time_capture(*p)) for j in range(5) for p in programs],
                    peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
        raise SystemExit
    for row in specs:
        row.update(segments=args.segments, ok=False)
        try:
            run(row)
        except Exception as exc:
            row["error"] = repr(exc)[:300]
        data["rows"].append(row)
        print(row["distance"], row["order"], row.get("shared"), sum(q["ok"] for q in row.get("probes", [])),
              row.get("error", "")[:70], flush=True)
        args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")

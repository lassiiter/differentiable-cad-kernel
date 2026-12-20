"""Measure planar extrusion motion, including editable frame, direction and holes."""

import argparse
from collections import Counter
import hashlib
import importlib.metadata
import json
from pathlib import Path
import random
import subprocess
import tempfile

import cadquery as cq
import numpy as np
import torch

import solidgrad as dc
import solidgrad._solidgrad
from validate_loft_motion import motion_errors
from validate_opening_replay import measure, replay, valid
from validate_spline_exchange import compare

SEED = 921463
CONFIRMATION = 134259
NAMES = "width depth shear_x shear_y height offset tilt rx rz cut hole_x half_side".split()


def cases(reserved, seed=SEED):
    rng = random.Random(seed)
    for i in range(24):
        kind = ("box", "notch", "one", "two")[i // 6]
        sign = (-1)**i
        if reserved:
            x = [rng.uniform(a, b) for a, b in (
                (11, 14), (8, 10), (-1, 1), (-1, 1), (4, 12), (-3, 3), (-.3, .3),
                (-60, 60), (-60, 60), (4.5, 5.8), (2.3, 3.7), (.5, 1.1))]
        else:
            x = [12., 9., .7, -.4, 7., -.3, .15, 23., -35., 5., 3., .8]
            if i % 6 < 2:
                x[2:4] = [0., 0.]
                x[6:9] = [0., 0., 0.]
        x[4] *= sign
        yield dict(id=i, kind=kind, clockwise=i % 6 in (1, 2, 3), reverse_holes=i % 3 == 1,
                   x=x[:{"box": 9, "notch": 10, "one": 12, "two": 12}[kind]])


def model(case):
    m = dc.Model()
    x = [m.param(k, v) for k, v in zip(NAMES, case["x"])]
    w, d, dx, dy, h, offset, tilt, rx, rz = x[:9]
    points = [(0, 0), (w, 0)]
    if len(x) > 9:
        points += [(w, x[9]), (6, x[9]), (6, d)]
    else:
        points += [(w, d)]
    points.append((0, d))
    holes = []
    if len(x) == 12:
        cx, r = x[10:]
        for a in [cx, w-cx] if case["kind"] == "two" else [cx]:
            loop = [(a-r, 2-r), (a+r, 2-r), (a+r, 2+r), (a-r, 2+r)]
            holes.append(loop[::-1] if case["reverse_holes"] else loop)
    p = m.extrude(points[::-1] if case["clockwise"] else points, (dx, dy, h),
                  origin=(offset, -1., 2.), x_dir=(1., 0., tilt), y_dir=(0., 2., 0.), holes=holes)
    return m.compile(p.rotate(rx, 0, 0).rotate(0, 0, rz))


def reference(x, kind):
    # Signed rectangle decomposition in sketch coordinates, followed
    # by the frame embedding and the oblique prism Jacobian.
    w, d, dx, dy, h, offset, tilt, rx, rz = x[:9]
    rectangles = [(w*d, w/2, d/2)]
    if kind != "box":
        cut = x[9]
        rectangles.append((-(w-6)*(d-cut), (6+w)/2, (cut+d)/2))
    if kind in ("one", "two"):
        cx, r = x[10:]
        rectangles.append((-4*r*r, cx, 2.))
        if kind == "two":
            rectangles.append((-4*r*r, w-cx, 2.))
    area, sx, sy = np.sum([(a, a*u, a*v) for a, u, v in rectangles], axis=0)
    length = np.sqrt(1+tilt**2)
    depth = (h-tilt*dx)/length
    center = np.array([offset+sx/(area*length)+dx/2, -1+sy/area+dy/2, 2+tilt*sx/(area*length)+h/2])
    sa, sb = np.sin(np.array([rx, rz])*np.pi/180)
    ca, cb = np.cos(np.array([rx, rz])*np.pi/180)
    rot = np.array([[cb, -sb, 0], [sb, cb, 0], [0, 0, 1]]) @ np.array(
        [[1, 0, 0], [0, ca, -sa], [0, sa, ca]])
    return area*depth*np.sign(depth.real), rot @ center


def check(row, path):
    p = model(row)
    x, kind = np.array(row["x"]), row["kind"]
    expected = reference(x, kind)[0]
    gradient = [reference(x+1e-20j*e, kind)[0].imag/1e-20 for e in np.eye(len(x))]
    row.update(volume_mm3=expected, gradient=gradient, probes=[])
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    for key, delta in (("step", 0.), ("edited", .2)):
        u = x.copy()
        u[0] += delta
        u[4] += delta*np.sign(x[4])
        step = p.export_step(u.tolist(), path)
        result = compare(step, *reference(u, kind))
        shape = cq.importers.importStep(str(step)).val()
        result["inner_loops"] = sorted(len(f.innerWires()) for f in shape.Faces() if f.innerWires())
        row[key] = result
    wires = {"one": [1, 1], "two": [2, 2]}.get(kind, [])
    row["geometry"] = all(row[k]["ok"] and row[k]["inner_loops"] == wires for k in ("step", "edited"))

    def capture(u, probe=1e-6):
        return p.forward_with_normals(u, mesh_dtype=u.dtype, retain_handle=True,
                                      circle_segments=32, probe_h=probe)

    base = capture(t.detach())
    row["base"] = measure(*base[:4])
    if not row["base"]["closed"]:
        vertices, faces = base[:2]
        directed = Counter((a, b) for face in faces.tolist()
                           for a, b in zip(face, face[1:]+face[:1]))
        row["unpaired"] = [dict(edge=[a, b], points=vertices[[a, b]].tolist(), count=n,
                                opposite=directed[b, a]) for (a, b), n in sorted(directed.items())
                           if n != 1 or directed[b, a] != 1]
    row["edits"] = []
    for i, unit in enumerate(torch.eye(len(t), dtype=t.dtype)):
        for h in (1e-5, -1e-5, 5e-6, -5e-6):
            change = dict(parameter=i, step=h, ok=False)
            try:
                u = t.detach()+h*unit
                fresh = capture(u)
                q = replay(base, fresh, u, "control")
                change.update(fresh=measure(*fresh[:4]), replay=q,
                              layout=base[-1].handle.same_mesh_layout(fresh[-1].handle))
                change["ok"] = valid(change["fresh"]) and q["ok"] and q["same_signature"] and change["layout"]
            except Exception as exc:
                change["error"] = repr(exc)[:400]
            row["edits"].append(change)
    row["stable"] = valid(row["base"]) and all(e["ok"] for e in row["edits"])

    def sample(u, probe=1e-6):
        v, f, n, _, _, meta = capture(u, probe)
        return v, f, n, meta

    for probe in (1e-4, 1e-8, 1e-6):
        v, f, n, meta = sample(t, probe)
        layout = meta.handle
        a, b, c = v[f.long()].unbind(1)
        volume = (a*torch.cross(b, c, dim=1)).sum()/6
        g, = torch.autograd.grad(volume, t, retain_graph=True)
        row["probes"].append(dict(h=probe, volume_abs=abs(volume.item()-expected),
                                  gradient=g.tolist(), grad_abs=float((g-t.new_tensor(gradient)).abs().max()),
                                  seeding=layout.analytical_seeding_stats(probe)))
    if row["stable"]:
        row["differences"] = motion_errors(sample, t, v, f, n, meta)
    row["motion"] = bool(row["stable"] and all(max(q["volume_abs"], q["grad_abs"]) < 1e-6 for q in row["probes"])
                         and all(e < 1e-6 for r in row["differences"] for k, e in r.items() if k != "delta"))
    row["analytical"] = all(q["seeding"]["local_probe_steps"] == q["seeding"]["full_fallback_params"] == 0
                            for q in row["probes"])
    return row["geometry"] and row["motion"] and row["analytical"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--reserved", dest="seed", action="store_const", const=SEED)
    group.add_argument("--confirmation", dest="seed", action="store_const", const=CONFIRMATION)
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  occt=importlib.metadata.version("cadquery-ocp"), seed=args.seed, rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for row in cases(args.seed is not None, args.seed or SEED):
            try:
                row["ok"] = check(row, Path(tmp)/"part.step")
            except Exception as exc:
                row.update(ok=False, error=repr(exc)[:400])
            report["rows"].append(row)
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
            print(row["id"], row["kind"], row["ok"], row.get("error", ""), flush=True)
    raise SystemExit(int(len(report["rows"]) != 24 or not all(r["ok"] for r in report["rows"])))

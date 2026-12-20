"""Rotate a circular stock seam or the entire sampling frame at fixed dimensions."""

import argparse
import json
import math
from pathlib import Path
import random
import resource
import tempfile
from time import perf_counter

import torch

from probe_blind_sampling import header, measure, model, target, vectors, volume
from validate_blind_motion import inspect_step, mesh_rings
from validate_inclined_tips import selected


def samples(reserved):
    if not reserved:
        for i, spec in selected():
            yield i, spec, (0., *(sign*h for h in (1e-6, 1e-4, .01, 1., 19.) for sign in (-1, 1)))
        return
    draw = random.Random(903113).uniform
    rotation = random.Random(903117).uniform
    for i in range(24):
        big, r = draw(4.5, 6.5), draw(1.2, 1.6)
        y, tilt = (-1)**(i//2)*draw(.15, .6), (-1)**(i//4)*draw(5., 25.)
        tip = -1 if i % 2 == 0 else 1
        pitch = math.tau/(24*math.ceil(math.pi/math.acos(1.-.001/big)))
        y = big*math.sin(round(math.asin((y+tip*r)/big)/pitch)*pitch)-tip*r
        x = [big, r, y, 8., draw(10., 75.), draw(-50., 50.), -2., tilt, draw(-2., 1.), 10.]
        yield i, dict(x=x, sign=(-1)**i, reverse=bool(i % 3)), (0., rotation(-30., 30.))


def capture(p, x, angle, rec):
    t = torch.tensor([*x, angle], dtype=torch.float64, requires_grad=True)
    start = perf_counter()
    try:
        v, f, n, a, _, m = p.forward_with_normals(t, circle_segments=48, height_segments=1,
                                                   mesh_dtype=t.dtype, retain_handle=True)
    finally:
        rec["ms"] = 1000*(perf_counter()-start)
    rec["mesh"] = measure(v.detach(), f, n.detach(), a)
    rec["rings"] = mesh_rings(x, rec["sign"], v.detach().numpy(), f.numpy())
    pose = math.radians(x[5])
    z = -math.sin(pose)*v[:, 1].detach()+math.cos(pose)*v[:, 2].detach()
    rec["extent"] = [float(z.min()), float(z.max())]
    rec["seeds"] = m.handle.analytical_seeding_stats()
    return t, v, f, n, m.handle


def evaluate(row, angles, path, reserved):
    s = row["spec"]
    x, sign = s["x"], s["sign"]
    p = model(x, sign, s["reverse"], fixed=True, grid=row["grid"], pure=True)
    row["reference"] = target(x)
    samples = {}
    base = None
    for angle in angles:
        rec = dict(angle=angle, sign=sign)
        row["states"].append(rec)
        handle = None
        try:
            t, v, f, n, handle = capture(p, x, angle, rec)
            rate, = torch.autograd.grad(volume(v, f), t, retain_graph=angle == 0.)
            rec["rate"] = float(rate[-1])
            if angle == 0.:
                rng = torch.Generator().manual_seed(289)
                w, z = [torch.randn(q.shape, dtype=t.dtype, generator=rng)/len(q) for q in (v, n)]
                dv = vectors(handle.forward_velocities_bytes(10))
                gv, = torch.autograd.grad((w*v).sum(), t, retain_graph=True)
                gn, = torch.autograd.grad((z*n).sum(), t)
                rec.update(speed=float(dv.abs().max()), adjoint=float(abs((w*dv).sum()-gv[-1])),
                           position=float(gv[-1]), normal=float(gn[-1]))
                base = handle, v.detach(), n.detach()
            if base is not None:
                old, points, normals = base
                rec["signature"] = old.signature == handle.signature
                rec["layout"] = old.same_mesh_layout(handle)
                if rec["layout"]:
                    rec.update(position_change=float((points-v.detach()).abs().max()),
                               normal_change=float((normals-n.detach()).abs().max()))
                if angle and abs(angle) <= 1e-4:
                    try:
                        vp = vectors(old.evaluate_frozen_f64_bytes(t.tolist()))
                        np = vectors(old.evaluate_frozen_normals_f64_bytes(t.tolist()))
                        if rec["layout"]:
                            rec["replay"] = [float((v.detach()-vp).abs().max()), float((n.detach()-np).abs().max())]
                        else:
                            rec["replay"] = "layout mismatch"
                        samples[angle] = (v.detach(), n.detach(), vp, np)
                    except Exception as exc:
                        rec["replay"] = type(exc).__name__
        except Exception as exc:
            rec["error"] = repr(exc)[:350]
        if (reserved and angle) or abs(angle) in (1e-6, 19.):
            for name in ("direct", "captured"):
                if name == "captured" and handle is None:
                    continue
                try:
                    data = (p.rust_program.export_step_bytes([*x, angle]) if name == "direct"
                            else handle.export_step_bytes())
                    rec[name] = inspect_step(data, path, x, sign, False)
                except Exception as exc:
                    rec[name] = dict(error=repr(exc)[:350])
    for h in (1e-6, 1e-4):
        if h not in samples or -h not in samples:
            continue
        if not all(q.get("layout") for q in row["states"] if abs(q["angle"]) == h):
            continue
        a, b = samples[-h], samples[h]
        for k, name in ((0, "fresh"), (2, "frozen")):
            dx, dn = ((b[j]-a[j])/(2*h) for j in (k, k+1))
            row["probes"].append(dict(h=h, route=name, velocity=float((dx-dv).abs().max()),
                                      position=float(abs((dx*w).sum()-gv[-1])),
                                      normal=float(abs((dn*z).sum()-gn[-1]))))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("mode", choices=("seam", "grid"))
    parser.add_argument("--reserved", action="store_true")
    parser.add_argument("--slice", type=int, nargs=2, metavar=("START", "STOP"))
    args = parser.parse_args()
    data = dict(**header(), grid=args.mode == "grid", reserved=args.reserved, rows=[])
    with tempfile.TemporaryDirectory() as work:
        for k, (i, spec, angles) in enumerate(samples(args.reserved)):
            if args.slice and not args.slice[0] <= k < args.slice[1]:
                continue
            row = dict(i=i, spec=spec, grid=data["grid"], states=[], probes=[])
            evaluate(row, angles, Path(work)/"part.step", args.reserved)
            data["rows"].append(row)
            print(i, [q["mesh"]["vertices"] if "mesh" in q else 0 for q in row["states"]],
                  next((q["error"] for q in row["states"] if "error" in q), ""), flush=True)
            data["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            tmp = args.output.with_suffix(".tmp")
            tmp.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
            tmp.replace(args.output)

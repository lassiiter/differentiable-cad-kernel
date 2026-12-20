"""Compare a moving stock phase and an anchored partition at the same tips."""

import argparse
import json
import math
from pathlib import Path
import tempfile
from time import perf_counter

import torch

from probe_blind_sampling import cases, header, measure, model, slope, target, valid, vectors, volume
from validate_blind_motion import inspect_step
from validate_bore_arrays import analytical


def selected():
    # Retain the generated entrance and axis, testing both tip locations.
    source = list(cases("lateral"))
    for i, s in enumerate(cases("tips")):
        base = source[i//16]
        if s["h"] == 5e-5 and s["sign"] == base["sign"] and s["reverse"] == base["reverse"]:
            yield i, s


def angular_rate(i, spec):
    # d(azimuth)/dy at the targeted extremum. Angles are in degrees
    # in the DAG. Negative x is the entrance for a positive drill.
    big, radius, y = spec["x"][:3]
    tip = -1 if i % 16 < 8 else 1
    return -spec["sign"]*math.degrees(1./math.sqrt(big**2-(y+tip*radius)**2))


def motion(row, path, grid):
    s = row["spec"]
    x, h = s["x"], s["h"]
    start = perf_counter()
    p = model(x, s["sign"], s["reverse"], fixed=True, stock_rate=row["stock_rate"], grid=grid)
    row["compile_ms"] = 1000*(perf_counter()-start)
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=48, height_segments=1,
                                      mesh_dtype=u.dtype, retain_handle=True)

    v, f, n, a, _, meta = sample(t)
    handle = meta.handle
    row["mesh"] = measure(v.detach(), f, n.detach(), a)
    row["seeds"] = handle.analytical_seeding_stats()
    rng = torch.Generator().manual_seed(289)
    w, z = [torch.randn(q.shape, dtype=t.dtype, generator=rng)/len(q) for q in (v, n)]
    gv, = torch.autograd.grad((v*w).sum(), t, retain_graph=True)
    gn, = torch.autograd.grad((n*z).sum(), t, retain_graph=True)
    grad, = torch.autograd.grad(volume(v, f), t)
    row["rate"] = float(grad[2])
    dv = vectors(handle.forward_velocities_bytes(2))
    row["adjoint"] = float(abs(gv[2]-(dv*w).sum()))
    angle = math.radians(x[5])
    height = -v[:, 1].detach()*math.sin(angle)+v[:, 2].detach()*math.cos(angle)
    cap = (height.abs() < 1e-8) | ((height-16.).abs() < 1e-8)
    row["cap_vertices"] = int(cap.sum())
    row["cap_speed"] = float(dv[cap].norm(dim=1).max())
    samples = []
    for side in (-1, 1):
        u = t.detach().clone()
        u[2] += side*h
        q, g, m, b, _, new = sample(u)
        end = dict(side=side, mesh=measure(q, g, m, b),
                   layout=handle.same_mesh_layout(new.handle),
                   signature=meta.signature == new.signature,
                   indices=torch.equal(f, g) and torch.equal(a, b))
        row["ends"].append(end)
        if not row["stock_rate"]:
            end["step"] = inspect_step(new.handle.export_step_bytes(), path, u.tolist(), s["sign"], False)
        if end["layout"] and end["signature"] and end["indices"]:
            fv = vectors(handle.evaluate_frozen_f64_bytes(u.tolist()))
            fn = vectors(handle.evaluate_frozen_normals_f64_bytes(u.tolist()))
            end["replay"] = valid(measure(fv, f, fn, a))
            end["position"] = float((q-fv).abs().max())
            end["normal"] = float((m-fn).abs().max())
            samples.append((q, m, fv, fn))
    if len(samples) == 2:
        lo, hi = samples
        row["errors"] = {}
        for index, name in ((0, "fresh"), (2, "frozen")):
            dx, dn = [(hi[j]-lo[j])/(2*h) for j in (index, index+1)]
            row["errors"][name] = dict(velocity=float((dv-dx).abs().max()),
                                       position=float(abs(gv[2]-(w*dx).sum())),
                                       normal=float(abs(gn[2]-(z*dn).sum())))


def passed(row):
    if "error" in row or "errors" not in row:
        return False
    s = row["spec"]
    x = s["x"]
    left, right = row["ends"]
    central = (right["mesh"]["signed_mm3"]-left["mesh"]["signed_mm3"])/(2*s["h"])
    ref = slope(x, 2)
    return (analytical(row["seeds"]) and valid(row["mesh"]) and row["adjoint"] < 1e-6
            and abs(row["mesh"]["signed_mm3"]/target(x)["volume"]-1.) < .01
            and max(abs(g/ref-1.) for g in (central, row["rate"])) < .01
            and all(e["layout"] and e["signature"] and e["indices"] and valid(e["mesh"])
                    and e["replay"] and max(e["position"], e["normal"]) < 1e-7 for e in row["ends"])
            and all(max(row["errors"][k].values()) < 1e-6 for k in ("fresh", "frozen")))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    policy = parser.add_mutually_exclusive_group()
    policy.add_argument("--seam", action="store_true", help="rotate only the stock before cutting")
    policy.add_argument("--grid", action="store_true", help="rotate the full cap grid after cutting")
    args = parser.parse_args()
    data = dict(**header(), moving=args.seam or args.grid, grid=args.grid, rows=[])
    with tempfile.TemporaryDirectory() as temp:
        for i, spec in selected():
            row = dict(i=i, spec=spec, stock_rate=angular_rate(i, spec) if data["moving"] else 0., ends=[])
            try:
                motion(row, Path(temp)/"tip.step", args.grid)
            except Exception as exc:
                row["error"] = repr(exc)[:350]
            row["ok"] = passed(row)
            data["rows"].append(row)
            print(i, row["ok"], row.get("error", ""), flush=True)
    args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")

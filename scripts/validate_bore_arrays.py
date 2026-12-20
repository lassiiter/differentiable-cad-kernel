"""Evaluate independent circular through cuts in longer histories. Units are mm and degrees."""

import argparse
import hashlib
import json
from pathlib import Path
import random
import resource
import subprocess
import tempfile

import cadquery as cq
import numpy as np
import torch

import solidgrad as dc
import solidgrad._solidgrad
from probe_bore_arrays import cases as screen, model, reference
from profile_bicubic_block import profile
from validate_loft_motion import vectors
from validate_opening_replay import measure, valid
from validate_spline_exchange import compare

SEED = 628341
STEPS = (5e-6, 1e-6)
RESOLUTIONS = (24, 48)


def cases(reserved=False):
    rng = random.Random(SEED) if reserved else None
    for stock, case in enumerate(list(screen())[2:]):
        order = case["order"]
        nx, ny = case["grid"]
        x = case["x"]
        orders = [order, order[::-1], [j*nx+i for i in range(nx) for j in range(ny)]]
        if reserved:
            x[:5] = [rng.uniform(7., 9.), *(rng.uniform(-1.5, 1.5) for _ in range(4))]
            for j in order:
                x[5+3*j] += rng.uniform(-.1, .1)
                x[6+3*j] += rng.uniform(-.1, .1)
                x[7+3*j] = rng.uniform(.6, .8)
            x[-2:] = [rng.uniform(-40., 40.) for _ in range(2)]
            rng.shuffle(order)
            orders = [order]
        for k, sequence in enumerate(orders):
            yield dict(stock=stock, variant=k, grid=case["grid"], x=x.copy(), order=sequence)


def controls():
    for count in (4, 12):
        for kind in ("touch_first", "overlap_first", "touch_previous", "edge", "blind"):
            r = next(c for c in cases() if len(c["order"]) == count)
            x = r["x"]
            if kind.endswith("first"):
                x[-5:-3] = [x[5]+(1.5 if kind == "touch_first" else 1.4), x[6]]
            if kind == "touch_previous":
                x[-5:-3] = [x[-8]+1.5, x[-7]]
            if kind == "edge":
                x[-5] = 12.-x[-3]
            yield dict(**r, kind=kind)


def reject(row, p, path):
    x = row["x"]
    for name, operation in (("step", lambda: p.export_step(x, path)), ("capture", lambda: p.capture(x))):
        try:
            operation()
            row[name] = "accepted"
        except dc.CadBuildError as exc:
            row[name] = str(exc)[:400]
    return all("uncertified" in row[k] for k in ("step", "capture"))


def analytical(stats):
    return stats["local_probe_steps"] == stats["full_fallback_params"] == 0


def static(row, p, path, *, edit=.1):
    x, order = row["x"], row["order"]
    for name, increment in (("step", 0.), ("edit", edit)):
        y = x.copy()
        y[7+3*order[-1]] += increment
        step = p.export_step(y, path)
        q = row[name] = compare(step, *reference(y))
        solid = cq.importers.importStep(str(step)).val()
        q["wires"] = sorted(len(f.innerWires()) for f in solid.Faces() if f.innerWires())
        q["ok"] = q["ok"] and q["wires"] == [len(order)]*2
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v0 = reference(x)[0]
    expected = np.array([reference(x+1e-20j*e)[0].imag/1e-20 for e in np.eye(len(x))[:-2]])
    scale = [expected[0], *([120/16]*4),
             *[s for i in range(7, len(x)-2, 3) for s in (2*x[0]*x[i], 2*x[0]*x[i], abs(expected[i]))]]
    row.update(expected_mm3=float(v0), expected_gradient=expected.tolist())
    for n in RESOLUTIONS:
        v, f, m, a, _, meta = p.forward_with_normals(t, circle_segments=n, mesh_dtype=t.dtype, retain_handle=True)
        q = row[str(n)] = measure(v.detach(), f, m.detach(), a)
        q["rounded"] = measure(v.detach().float().double(), f, m.detach(), a)
        q["seeding"] = meta.handle.analytical_seeding_stats()
        first, second, third = v[f.long()].unbind(1)
        volume = (first*torch.cross(second, third, dim=1)).sum()/6
        g, = torch.autograd.grad(volume, t)
        q.update(volume_rel=float(abs(volume.item()/v0-1)), gradient=g.tolist(),
                 scaled_grad=(np.abs(g.numpy()[:-2]-expected)/scale).tolist(), pose_abs=g[-2:].abs().max().item())
        q["ok"] = (valid(q) and valid(q["rounded"]) and analytical(q["seeding"])
                   and (n != 48 or (q["volume_rel"] < .01 and max(q["scaled_grad"]) < .01 and q["pose_abs"] < 1e-6)))
    return all(row[k]["ok"] for k in ("step", "edit", "24", "48"))


def native(row, p, binary):
    data = subprocess.run([binary], input=json.dumps(dict(x=row["x"], spec=p.spec_json))+"\n",
                          text=True, capture_output=True, check=True)
    result = row["result"] = json.loads(data.stdout)
    count = len(row["order"])
    return (result.get("loops") == 2 and result["stations"] == 0
            and all(q["segments"] == n and q["paired"] and q["same_buffers"] and q["complete"]
                    and q["min_cos"] > 0 and q["faces"] == count+6 and q["shared"] == count*384+4*n
                    and q["min_area_mm2"] > 0 and q["disagree"] == 0 and "seeding" in q
                    and q["seeding"]["fallback"] == q["seeding"]["probes"] == 0
                    for q, n in zip(result["rows"], RESOLUTIONS, strict=True)))


def parameters(order):
    for i in (order[0], order[len(order)//2], order[-1]):
        yield from range(5+3*i, 8+3*i)
    yield from (1, 5+3*len(order), 6+3*len(order))


def rounded_cosine(v, f, normals, attrs):
    """Reuse edge incidence and check the actual per-corner rounded orientation."""
    a, b, c = v.float().double()[f.long()].unbind(1)
    cross = torch.cross(b-a, c-a, dim=1)
    unit = cross/cross.norm(dim=1, keepdim=True).clamp_min(1e-300)
    return float((unit[:, None]*normals[attrs.long()]).sum(-1).min())


def motion(row, p, n, *, indices=None, check_rounding=False, steps=STEPS):
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=n, mesh_dtype=t.dtype, retain_handle=True)

    base = sample(t)
    v, f, m, a, _, meta = base
    row["base"] = measure(v.detach(), f, m.detach(), a)
    handle = meta.handle
    row["seeding"] = handle.analytical_seeding_stats()
    rng = torch.Generator().manual_seed(289)
    w, z = [torch.randn(u.shape, dtype=t.dtype, generator=rng)/len(u) for u in (v, m)]
    gv, = torch.autograd.grad((v*w).sum(), t, retain_graph=True)
    gn, = torch.autograd.grad((m*z).sum(), t)
    row["probes"] = []
    for i in parameters(row["order"]) if indices is None else indices:
        velocity = vectors(handle.forward_velocities_bytes(i))
        for h in steps:
            q = dict(parameter=i, h=h, ends=[], ok=False)
            row["probes"].append(q)
            try:
                ends = []
                for sign in (1, -1):
                    u = t.detach().clone()
                    u[i] += sign*h
                    fresh = sample(u)
                    b = dict(sign=sign, same_layout=handle.same_mesh_layout(fresh[-1].handle),
                             mesh=measure(*fresh[:4]))
                    q["ends"].append(b)
                    # Evaluate both buffers once per signed edit.
                    b["signature"] = meta.signature == fresh[-1].signature
                    fv = vectors(handle.evaluate_frozen_f64_bytes(u.tolist()))
                    fn = vectors(handle.evaluate_frozen_normals_f64_bytes(u.tolist()))
                    b["replay"] = measure(fv, f, fn, a)
                    if fresh[0].shape == fv.shape and fresh[2].shape == fn.shape:
                        b.update(position_mm=float((fresh[0]-fv).abs().max()), normal=float((fresh[2]-fn).abs().max()))
                    b["ok"] = (b["same_layout"] and b["signature"] and valid(b["mesh"]) and valid(b["replay"])
                               and max(b["position_mm"], b["normal"]) < 1e-7)
                    if check_rounding:
                        b["rounded_cos"] = rounded_cosine(*fresh[:4])
                        b["rounded_replay_cos"] = rounded_cosine(fv, f, fn, a)
                        b["ok"] = b["ok"] and min(b["rounded_cos"], b["rounded_replay_cos"]) > 0
                    ends.append((fresh[0], fresh[2], fv, fn))
                if not all(b["ok"] for b in q["ends"]):
                    continue
                dv, dn, rv, rn = [(plus-minus)/(2*h) for plus, minus in zip(*ends)]
                errs = q["errors"] = dict(adjoint=float(abs(gv[i]-(w*velocity).sum())))
                for k, rate, normals in (("fresh", dv, dn), ("frozen", rv, rn)):
                    errs[k+"_velocity"] = float((velocity-rate).abs().max())
                    errs[k+"_position"] = float(abs(gv[i]-(w*rate).sum()))
                    errs[k+"_normal"] = float(abs(gn[i]-(z*normals).sum()))
                q["ok"] = max(errs.values()) < 1e-6
            except Exception as exc:
                q["error"] = repr(exc)[:400]
    return valid(row["base"]) and analytical(row["seeding"]) and all(q["ok"] for q in row["probes"])


def inputs(mode, reserved, shard, count):
    if mode == "controls":
        yield from controls()
        return
    for i, case in enumerate(cases(reserved)):
        if count and count != len(case["order"]):
            continue
        if mode == "cost" and (case["variant"] or case["stock"] % 2):
            continue
        if mode == "motion":
            if i % shard[1] == shard[0]:
                for n in RESOLUTIONS:
                    yield dict(**case, segments=n)
        else:
            yield case


def run(args):
    mode, path = args.mode, args.output
    digest = lambda path: hashlib.sha256(Path(path).read_bytes()).hexdigest()
    metadata = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                    sha256=digest(solidgrad._solidgrad.__file__), mode=mode, shard=args.shard, count=args.count,
                    seed=SEED if args.reserved else None)
    if mode == "native":
        metadata["native_sha256"] = digest(args.binary)
    rows = []
    if path.exists():
        old = json.loads(path.read_bytes())
        rows = old.pop("rows")
        if old != metadata:
            raise ValueError("Use a fresh path for a different build or sample")
    with tempfile.TemporaryDirectory() as tmp:
        for i, case in enumerate(inputs(mode, args.reserved, args.shard, args.count)):
            if i < len(rows):
                if any(rows[i][k] != v for k, v in case.items()):
                    raise ValueError("Input changed")
                continue
            row = dict(**case, ok=False)
            try:
                order = row["order"]
                p = model(row["x"], order, blind=row.get("kind") == "blind")
                file = Path(tmp)/f"{i}.step"
                if mode == "controls":
                    row["ok"] = reject(row, p, file)
                elif mode == "native":
                    row["ok"] = native(row, p, args.binary)
                elif mode == "static":
                    row["ok"] = static(row, p, file)
                elif mode == "cost":
                    row["samples"] = [profile(row["x"], n, lambda x: model(x, order)) for n in RESOLUTIONS]
                    row["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                    row["ok"] = True
                else:
                    row["ok"] = motion(row, p, row["segments"])
            except Exception as exc:
                row["error"] = repr(exc)[:500]
            rows.append(row)
            temp = path.with_suffix(".tmp")
            temp.write_text(json.dumps(dict(**metadata, rows=rows), allow_nan=False, indent=2)+"\n")
            temp.replace(path)
            print(i, row["stock"], row["variant"], row.get("segments", 0), row["ok"],
                  sum(q["ok"] for q in row.get("probes", [])), row.get("error", ""), flush=True)
    return rows and all(r["ok"] for r in rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--mode", choices=("controls", "static", "native", "motion", "cost"), default="static")
    parser.add_argument("--reserved", action="store_true")
    parser.add_argument("--binary", type=Path, default=Path("target/release/examples/inspect_square_pair"))
    parser.add_argument("--shard", nargs=2, type=int, default=[0, 1])
    parser.add_argument("--count", type=int, choices=[4, 6, 9, 12])
    args = parser.parse_args()
    if args.shard != [0, 1] and (args.mode != "motion" or not 0 <= args.shard[0] < args.shard[1]):
        parser.error("Use --shard INDEX COUNT for motion only, with a zero-based index")
    raise SystemExit(0 if run(args) else 1)

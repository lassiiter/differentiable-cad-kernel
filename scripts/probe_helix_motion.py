"""Helical tube motion and volume checks on the four clear development controls."""

import argparse
import json
import math
import resource
from time import perf_counter_ns
from pathlib import Path

import torch

import solidgrad as dc
from probe_helix_clearance import cases, header, reserved, witness
from validate_bore_arrays import analytical, measure, valid, vectors
from probe_crossing_motion import volume

NAMES = ("wire", "path", "rise", "turns", "pitch")


def expected(x):
    r, radius, h, turns, _ = x
    length = math.hypot(math.tau*turns*radius, h)
    v = math.pi*r*r*length
    scale = v/length**2
    return v, [2*v/r, scale*(math.tau*turns)**2*radius,
               scale*h, scale*(math.tau*radius)**2*turns, 0.]


def model(x):
    m = dc.Model()
    r, radius, h, t, pitch = [m.param(k, z) for k, z in zip(NAMES, x, strict=True)]
    return m.compile(m.sweep_helix(r, radius, pitch, h, t))


def timing(spec):
    p = model([*spec, 6.])
    t = p.initial_theta(dtype=torch.float64)
    samples = []
    for _ in range(6):
        start = perf_counter_ns()
        try:
            v, f, _, _, _, meta = p.forward_with_normals(t, circle_segments=48,
                                                        mesh_dtype=t.dtype, retain_handle=True)
        except dc.CadBuildError as exc:
            samples.append(dict(refusal_ms=(perf_counter_ns()-start)*1e-6, reason=str(exc)))
            continue
        done = perf_counter_ns()
        loss = volume(v, f)
        backward = perf_counter_ns()
        grad, = torch.autograd.grad(loss, t)
        end = perf_counter_ns()
        if not torch.isfinite(grad).all():
            raise ValueError(spec)
        samples.append(dict(forward_ms=(done-start)*1e-6, reverse_ms=(end-backward)*1e-6,
                            vertices=len(v), build_ms=meta.handle.build_ms,
                            capture_ms=meta.handle.capture_ms))
    return dict(spec=spec, first=samples[0], repeats=samples[1:])


def cap_counts(x, vertices, triangles):
    """Count changed triangles lying entirely in each analytic end plane."""
    _, radius, height, turns, _ = x
    angle = math.tau*turns
    faces = vertices[triangles.long()]
    counts = []
    for end in (0, 1):
        c, s = math.cos(end*angle), math.sin(end*angle)
        center = vertices.new_tensor([radius*c, radius*s, height*end])
        axis = vertices.new_tensor([-radius*angle*s, radius*angle*c, height])
        distances = ((faces-center) @ (axis/axis.norm())).abs()
        counts.append(int((distances < 1e-8).all(1).sum()))
    return counts


def run(row):
    x = row["x"]
    p = model(x)
    t = p.initial_theta(dtype=torch.float64)

    def build(q):
        return p.forward_with_normals(q, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)

    v, f, n, a, _, meta = build(t)
    h = meta.handle
    row["mesh"] = measure(v.detach(), f, n.detach(), a)
    row["seeding"] = h.analytical_seeding_stats()
    target, rates = expected(x)
    row.update(target=target, expected=rates)
    vol = volume(v, f)
    grad, = torch.autograd.grad(vol, t, retain_graph=True)
    row.update(volume=float(vol.detach()), rates=grad.tolist())
    rng = torch.Generator().manual_seed(719)
    w, z = [torch.randn(q.shape, dtype=q.dtype, generator=rng)/len(q) for q in (v, n)]
    gv, = torch.autograd.grad((w*v).sum(), t, retain_graph=True)
    gn, = torch.autograd.grad((z*n).sum(), t)
    velocities = torch.stack([vectors(h.forward_velocities_bytes(i)) for i in range(len(x))])
    mixed = t.new_tensor((.3, -.7, .65, .5, .4))
    probes = row["probes"] = []
    for name, d in zip((*NAMES, "mixed"), (*torch.eye(len(x), dtype=t.dtype), mixed), strict=True):
        speed = (velocities*d[:, None, None]).sum(0)
        for step in (1e-5, 5e-6):
            record = dict(name=name, step=step, ends=[], ok=False)
            probes.append(record)
            sides = []
            for sign in (1, -1):
                q = t.detach()+d*(sign*step)
                e = dict(sign=sign)
                record["ends"].append(e)
                try:
                    fresh = build(q)
                    e.update(layout=h.same_mesh_layout(fresh[-1].handle),
                             signature=meta.signature == fresh[-1].signature,
                             fresh=valid(measure(*fresh[:4])))
                    vf = vectors(h.evaluate_frozen_f64_bytes(q.tolist()))
                    nf = vectors(h.evaluate_frozen_normals_f64_bytes(q.tolist()))
                    e["replay"] = valid(measure(vf, f, nf, a))
                    e.update(vertices=len(fresh[0]), triangles=len(fresh[1]),
                             changed=int((f != fresh[1]).any(1).sum()) if f.shape == fresh[1].shape else None)
                    if e["changed"]:
                        ids = (f != fresh[1]).any(1)
                        e["caps"] = cap_counts(x, v.detach(), f[ids])
                        e["new_caps"] = cap_counts(q.tolist(), fresh[0], fresh[1][ids])
                    if fresh[0].shape == vf.shape and fresh[2].shape == nf.shape:
                        e.update(position=float((fresh[0]-vf).abs().max()), normal=float((fresh[2]-nf).abs().max()))
                    sides.append((fresh[0], fresh[2], vf, nf))
                except Exception as exc:
                    e["error"] = repr(exc)[:300]
            if len(sides) != 2:
                continue
            errors = record["errors"] = dict(adjoint=float(abs(gv@d-(w*speed).sum())))
            for i, key in ((0, "fresh"), (2, "frozen")):
                if key == "fresh" and not all(e["layout"] for e in record["ends"]):
                    continue
                dv, dn = [(sides[0][j]-sides[1][j])/(2*step) for j in (i, i+1)]
                errors[key+"_speed"] = float((dv-speed).abs().max())
                for suffix, g, ref in (("position", gv, (w*dv).sum()), ("normal", gn, (z*dn).sum())):
                    errors[key+"_"+suffix] = float(abs(g@d-ref))/max(1., abs(float(ref)))
            record["ok"] = max(errors.values()) < 1e-6 and all(
                e["layout"] and e["signature"] and e["fresh"] and e["replay"] and max(e["position"], e["normal"]) < 1e-7
                for e in record["ends"])
    row["ok"] = analytical(row["seeding"]) and valid(row["mesh"]) and all(q["ok"] for q in probes)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--time", action="store_true")
    group.add_argument("--layout", action="store_true")
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    if args.time:
        data["rows"] = [timing(spec) for spec in cases()]
        data["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
        raise SystemExit
    for spec in (list(reserved(801483))[1::2] if args.layout else cases()):
        if not args.layout and witness(*spec)["clearance"] <= 0:
            continue
        row = dict(x=[*spec, 6.], ok=False)
        try:
            run(row)
        except Exception as exc:
            row["error"] = repr(exc)[:300]
        data["rows"].append(row)
        print(spec, row["ok"], sum(q["ok"] for q in row.get("probes", [])), row.get("error", ""), flush=True)
        args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")

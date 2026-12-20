"""Fresh and frozen derivatives of single through-bore finishes."""
import argparse
import json
import math
from pathlib import Path
import torch

from probe_bore_rims import cases, displaced, model, reference, header, volume
from validate_bore_arrays import analytical, measure, valid, vectors


def motion(row):
    spec = row["spec"]
    p = model(spec)
    t = p.initial_theta(dtype=torch.float64)

    _, target, slope = reference(spec)
    r, c = t.tolist()
    factor = 1. if spec["treatment"] == "chamfer" else 2. - math.pi/2.
    rates = [-math.pi*(20*r + factor*c*c), slope]
    probe(row, p, t, target, rates, ("drill", "finish"), (.6, -.8))


def probe(row, p, t, target, rates, names, direction, *, endpoint=None, steps=(1e-5, 5e-6)):
    """Common fresh and frozen probe for drill, finish and mixed directions."""
    def build(q):
        return p.forward_with_normals(q, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)

    v, f, n, a, _, meta = build(t)
    h = meta.handle
    row["mesh"] = measure(v.detach(), f, n.detach(), a)
    row["seeding"] = h.analytical_seeding_stats()
    row.update(target=target, expected=rates)
    vol = volume(v, f)
    grad, = torch.autograd.grad(vol, t, retain_graph=True)
    row.update(volume=float(vol.detach()), rates=grad.tolist())
    rng = torch.Generator().manual_seed(719)
    w, z = [torch.randn(q.shape, dtype=q.dtype, generator=rng)/len(q) for q in (v, n)]
    gv, = torch.autograd.grad((w*v).sum(), t, retain_graph=True)
    gn, = torch.autograd.grad((z*n).sum(), t)
    velocities = torch.stack([vectors(h.forward_velocities_bytes(i)) for i in range(len(t))])
    mixed = t.new_tensor(direction)
    probes = row["probes"] = []
    for name, d in zip((*names, "mixed"), (*torch.eye(len(t), dtype=t.dtype), mixed), strict=True):
        speed = (velocities*d[:, None, None]).sum(0)
        for step in steps:
            record = dict(name=name, step=step, ends=[], ok=False)
            probes.append(record)
            sides = []
            for sign in (1, -1):
                q = t.detach()+d*(sign*step)
                e = dict(sign=sign)
                record["ends"].append(e)
                try:
                    fresh = build(q)
                    if endpoint is not None:
                        endpoint(e, q, fresh[-1].handle)
                    e.update(layout=h.same_mesh_layout(fresh[-1].handle),
                             signature=meta.signature == fresh[-1].signature,
                             fresh=valid(measure(*fresh[:4])))
                    vf = vectors(h.evaluate_frozen_f64_bytes(q.tolist()))
                    nf = vectors(h.evaluate_frozen_normals_f64_bytes(q.tolist()))
                    e["replay"] = valid(measure(vf, f, nf, a))
                    e.update(vertices=len(fresh[0]), triangles=len(fresh[1]),
                             changed=int((f != fresh[1]).any(1).sum()) if f.shape == fresh[1].shape else None)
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
    row["ok"] = (analytical(row["seeding"]) and valid(row["mesh"])
                 and abs(row["volume"]/target-1) < .01
                 and all((abs(a/b-1) < .01 if b else abs(a) < 1e-7)
                         for a, b in zip(row["rates"], rates, strict=True))
                 and all(q["ok"] for q in probes))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--seed", type=int)
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    specs = cases() if args.seed is None else displaced(args.seed)
    for i, spec in enumerate(specs):
        if spec["treatment"] == "plain":
            continue
        row = dict(spec=spec, ok=False)
        try:
            motion(row)
        except Exception as exc:
            row["error"] = repr(exc)[:400]
        data["rows"].append(row)
        print(i, row["ok"], row.get("error", ""), sum(q["ok"] for q in row.get("probes", [])), flush=True)
        args.output.write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")

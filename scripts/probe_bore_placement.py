"""Explore additional motion on a plate after a single finish."""

import argparse
from itertools import product
import json
from pathlib import Path

import torch

import solidgrad as dc
from probe_bore_rims import header, measure, valid, volume
from validate_bore_arrays import vectors


def run(row):
    m = dc.Model()
    x, y, h, angle = [m.param(k, z) for k, z in zip(("x", "y", "height", "angle"), (8., 7., 10., 17.))]
    stock = m.cube(20., 15., h)
    if row["rounded"]:
        stock = stock.fillet_edges(1.5, direction=(0., 0., 1.))
    hole = m.cylinder(2., 12.).translate(x, y, -1.)
    part = stock - hole
    finish = part.fillet_edges if row["fillet"] else part.chamfer_edges
    p = m.compile(finish(.5, near=(10., 7., row["cap"])).rotate(angle, 0., 0.))
    t = p.initial_theta(dtype=torch.float64)

    def build(q):
        return p.forward_with_normals(q, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)

    v, f, n, a, _, meta = build(t)
    handle = meta.handle
    grad, = torch.autograd.grad(volume(v, f), t, retain_graph=True)
    row.update(valid=valid(measure(v.detach(), f, n.detach(), a)), names=p.param_names,
               seeding=handle.analytical_seeding_stats(), volume_rates=grad.tolist(), directions=[])
    rng = torch.Generator().manual_seed(820491)
    w, z = [torch.randn(q.shape, dtype=t.dtype, generator=rng)/len(q) for q in (v, n)]
    gv, = torch.autograd.grad((w*v).sum(), t, retain_graph=True)
    gn, = torch.autograd.grad((z*n).sum(), t)
    for k, name in enumerate(p.param_names):
        direction = dict(name=name)
        row["directions"].append(direction)
        try:
            speed = vectors(handle.forward_velocities_bytes(k))
            ends = []
            step = 1e-5
            for sign in (1., -1.):
                q = t.detach().clone()
                q[k] += sign*step
                fv, _, fn, _, _, fm = build(q)
                rv = vectors(handle.evaluate_frozen_f64_bytes(q.tolist()))
                rn = vectors(handle.evaluate_frozen_normals_f64_bytes(q.tolist()))
                ends.append((handle.same_mesh_layout(fm.handle), fv, fn, rv, rn))
            direction["layout"] = all(e[0] for e in ends)
            for j, label in ((1, "fresh"), (3, "frozen")):
                if j == 1 and not direction["layout"]:
                    continue
                dv, dn = [(ends[0][i]-ends[1][i])/(2*step) for i in (j, j+1)]
                direction[label] = dict(speed=float((speed-dv).abs().max()),
                                        position=float(abs(gv[k] - (dv*w).sum())),
                                        normal=float(abs(gn[k] - (dn*z).sum())))
        except Exception as exc:
            direction["error"] = repr(exc)[:300]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    for rounded, fillet, cap in product((False, True), (False, True), (0., 10.)):
        row = dict(rounded=rounded, fillet=fillet, cap=cap)
        try:
            run(row)
        except Exception as exc:
            row["exception"] = repr(exc)[:300]
        print(rounded, fillet, cap, row.get("exception", ""), flush=True)
        data["rows"].append(row)
        args.output.write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")

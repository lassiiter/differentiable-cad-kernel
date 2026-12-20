"""Recover three plate dimensions from synthetic mass properties, with fresh captures."""

import argparse
import json
import math
from pathlib import Path
import tempfile
from time import perf_counter

import cadquery as cq
import torch

from probe_bore_orders import cases, expected, header, model, profile
from probe_bore_rims import describe, measure, valid
from validate_bore_arrays import analytical

START = (1.8, 1.65, .4)


def observed(shape, volume):
    ref = describe(shape, volume)
    x, _, z = ref["centroid"]
    return torch.tensor([ref["volume"], ref["volume"]*(x-8.), ref["volume"]*(z-5.)], dtype=torch.float64)


def moments(v, f):
    a, b, c = (v-v.new_tensor([8., 7., 5.]))[f.long()].unbind(1)
    weights = (a*torch.cross(b, c, dim=1)).sum(1)/6.
    first = (weights[:, None]*(a+b+c)).sum(0)/4.
    return torch.stack((weights.sum(), first[0], first[2]))


def fit(p, target, n, steps):
    q = target.new_tensor(START)
    for _ in range(8):
        t = q.detach().requires_grad_()
        v, f, k, a, _, meta = p.forward_with_normals(t, circle_segments=n, mesh_dtype=t.dtype,
                                                     retain_handle=True)
        stats = meta.handle.analytical_seeding_stats()
        if not analytical(stats) or not valid(measure(v.detach(), f, k.detach(), a)):
            raise ValueError("capture or seeding failed")
        residual = moments(v, f)-target
        j = torch.stack([torch.autograd.grad(r, t, retain_graph=i < 2)[0]
                         for i, r in enumerate(residual.unbind())])
        steps.append(dict(x=t.tolist(), error=residual.tolist(), condition=float(torch.linalg.cond(j)),
                          seeding=stats, vertices=len(v)))
        if float(residual.detach().abs().max()) < 1e-8:
            return q
        delta = torch.linalg.solve(j, residual.detach())
        q = q - delta/max(1., float(delta.abs().max())/.2)
    return None


def run(row, path):
    spec = row["spec"]
    shape, volume, _ = expected(spec)
    target = observed(shape, volume)
    row["measurements"] = target.tolist()
    # Fixed starting dimensions also set the pick location. No reference
    # lengths or validation meshes enter the Newton iterations.
    p = model(dict(spec, radius=START[0], other=START[1], size=START[2]))
    row["steps"] = []
    start = perf_counter()
    q = fit(p, target, row["segments"], row["steps"])
    row["seconds"] = perf_counter()-start
    if q is None:
        return
    assess(row, p, q, path)


def assess(row, p, q, path):
    spec = row["spec"]
    truth = q.new_tensor([spec["radius"], spec["other"], spec["size"]])
    row.update(fitted=q.tolist(), relative=(q/truth-1.).abs().tolist())
    for label, increment in (("fit", 0.), ("edit", .05)):
        x = q.clone()
        x[2] += increment
        dims = dict(spec, radius=float(x[0]), other=float(x[1]), size=float(x[2]))
        ref, value, _ = expected(dims)
        p.export_step(x, path)
        result = cq.importers.importStep(str(path)).val()
        g = profile(result, dims, value)
        base = describe(ref, value)
        g["center_error"] = math.dist(g["centroid"], base["centroid"])
        truth_shape, truth_volume, _ = expected(dict(spec, size=spec["size"]+increment))
        truth_center = describe(truth_shape, truth_volume)["centroid"]
        g["intended_volume_error"] = abs(g["volume"]/truth_volume - 1.)
        g["intended_center_error"] = math.dist(g["centroid"], truth_center)
        row[label] = g


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), cadquery=cq.__version__, rows=[])
    data["extrapolation"] = []
    with tempfile.TemporaryDirectory() as tmp:
        for spec in cases(False):
            if spec["order"] != "ABF":
                continue
            for n in (48, 128):
                row = dict(spec=spec, segments=n)
                try:
                    run(row, Path(tmp)/"part.step")
                except Exception as exc:
                    row["error"] = repr(exc)[:400]
                data["rows"].append(row)
                print(spec["rounded"], spec["treatment"], n, len(row.get("steps", [])),
                      row.get("relative"), row.get("error", ""), flush=True)
                args.output.write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")
            # Post-hoc diagnostic on this development set only. The two
            # meshes do not guarantee a factor of two in each direction.
            result = dict(spec=spec)
            try:
                lo, hi = [torch.tensor(r["fitted"], dtype=torch.float64) for r in data["rows"][-2:]]
                p = model(dict(spec, radius=START[0], other=START[1], size=START[2]))
                assess(result, p, (4*hi-lo)/3., Path(tmp)/"extrapolated.step")
            except Exception as exc:
                result["error"] = repr(exc)[:400]
            data["extrapolation"].append(result)
            args.output.write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")

"""Screen cap seam crossings or thin walls after uniformly scaling both cylinders."""

import argparse
from itertools import product
import json
from pathlib import Path
import tempfile

import cadquery as cq
import torch

import solidgrad as dc
from probe_cross_drill import exact, header, measure as inspect
from probe_cross_drill_motion import analytical, measure, slope, valid, vectors, volume
from validate_cross_drill import topology


def trial(row, folder):
    k, direction, side = row["scale"], row["direction"], row["side"]
    offset = side*row.get("offset_magnitude", 1.5)
    m = dc.Model()
    r = m.param("radius", 1.5*k)
    stock = m.cylinder(5*k, 16*k, segments=48)
    tool = m.cylinder(r, 14*k, segments=48).rotate(0., direction*90., 0.)
    p = m.compile(stock-tool.translate(-7*k*direction, offset*k, 8*k))
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=48, height_segments=1,
                                      mesh_dtype=t.dtype, retain_handle=True)

    v, f, normals, attrs, _, meta = sample(t)
    handle = meta.handle
    row["mesh"] = measure(v.detach(), f, normals.detach(), attrs)
    row["seeding"] = handle.analytical_seeding_stats()
    if "offset_magnitude" in row:
        from probe_cross_wall import hits
        row["section"] = hits(v/k, f, side, 0.)
    expected = exact(offset)[0]*k**3
    row["mesh_error"] = abs(row["mesh"]["signed_mm3"]/expected-1.)
    grad, = torch.autograd.grad(volume(v, f), t)
    row["slope_error"] = abs(grad.item()/(slope(offset, 1.5)*k*k)-1.)
    dv = vectors(handle.forward_velocities_bytes(0))
    row["probes"] = []
    for h in (1e-6*k, 5e-6*k):
        q = dict(h=h, ends=[], ok=False)
        row["probes"].append(q)
        data = []
        for u in (t.detach()+h, t.detach()-h):
            end = {}
            q["ends"].append(end)
            try:
                fresh = sample(u)
                end.update(mesh=measure(*fresh[:4]), layout=handle.same_mesh_layout(fresh[-1].handle),
                           signature=meta.signature == fresh[-1].signature)
                fv = vectors(handle.evaluate_frozen_f64_bytes(u.tolist()))
                fn = vectors(handle.evaluate_frozen_normals_f64_bytes(u.tolist()))
                end["replay"] = measure(fv, f, fn, attrs)
                if end["layout"]:
                    end.update(position=float((fresh[0]-fv).abs().max()),
                               normal=float((fresh[2]-fn).abs().max()))
                    data.append((fresh[0], fv))
            except Exception as exc:
                end["error"] = repr(exc)[:300]
        if len(data) == 2:
            q["errors"] = [float((dv-(a-b)/(2*h)).abs().max()) for a, b in zip(*data)]
            q["ok"] = max(q["errors"]) < 1e-6 and all(
                e["signature"] and valid(e["mesh"]) and valid(e["replay"])
                and max(e["position"], e["normal"]) < 1e-7 for e in q["ends"])
    path = folder/"scale.step"
    data = handle.export_step_bytes()
    path.write_bytes(data)
    shape, = cq.importers.importStep(str(path)).vals()
    row["step"] = dict(**inspect(shape, expected), shared=topology(data))
    row["ok"] = (valid(row["mesh"]) and analytical(row["seeding"]) and row["step"]["ok"]
                 and row["step"]["shared"] and max(row["slope_error"], row["mesh_error"]) < .01
                 and all(q["ok"] for q in row["probes"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--thin", action="store_true", help="use a 0.0001 mm clearance before scaling")
    args = parser.parse_args()
    result = dict(**header(), rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for scale, sign, side in product((.25, .5, 2., 4.), (1, -1), (1, -1)):
            row = dict(scale=scale, direction=sign, side=side, ok=False)
            if args.thin:
                row["offset_magnitude"] = 3.4999
            try:
                trial(row, Path(tmp))
            except Exception as exc:
                row["error"] = repr(exc)[:300]
            result["rows"].append(row)
            args.output.write_text(json.dumps(result, allow_nan=False, separators=(",", ":"))+"\n")
            print(scale, sign, side, row["ok"], row.get("slope_error"), row.get("error", ""), flush=True)

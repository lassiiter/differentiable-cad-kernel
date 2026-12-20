"""Localize failures on regular mounting plates before applying an edge treatment."""
import argparse
from itertools import product
import json
import math
from pathlib import Path
import tempfile

import cadquery as cq
import torch

import solidgrad as dc
from probe_bore_rims import describe, header, measure


def cases(threshold=False):
    if threshold:
        # Only the untrimmed supporting cylinders can be tangent here.
        for delta in (-.1, -.01, -.001, -1e-5, -1e-7, 0., 1e-7, 1e-5, .001, .01, .1):
            yield dict(corner=1.5, margin=1.5+(1.5+1.25+delta)/math.sqrt(2.), count=1, delta=delta)
        return
    for corner, margin, count in product((0., 1., 1.5), (3., 3.5, 4.), range(1, 5)):
        yield dict(corner=corner, margin=margin, count=count)


def run(row, path):
    s = row["spec"]
    c, d, count = (s[k] for k in ("corner", "margin", "count"))
    expected = 10.*(12.**2-(4.-math.pi)*c*c-count*math.pi*1.25**2)
    m = dc.Model()
    r = m.param("radius", 1.25)
    part = m.cube(12., 12., 10.)
    if c:
        part = part.fillet_edges(c, direction=(0., 0., 1.))
    for y, x in list(product((d, 12.-d), repeat=2))[:count]:
        part = part-m.cylinder(r, 12.).translate(x, y, -1.)
    finish = part.chamfer_edges(.35, near=(d+1.25, d, 10.))
    for k, body in (("plain", part), ("finished", finish)):
        v0 = expected if k == "plain" else expected-math.pi*.35**2*(1.25+.35/3.)
        p = m.compile(body)
        t = p.initial_theta(dtype=torch.float64)
        rec = row[k] = dict(expected=v0)
        try:
            p.export_step(t, path)
            rec["direct"] = describe(cq.importers.importStep(str(path)).val(), v0)
        except dc.SolidGradError as exc:
            rec["direct_error"] = str(exc)
        try:
            v, f, n, a, _, meta = p.forward_with_normals(t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
            h = meta.handle
            rec.update(mesh=measure(v.detach(), f, n.detach(), a), seeds=h.analytical_seeding_stats())
            rec["mass"] = h.plate_moments()
        except dc.SolidGradError as exc:
            rec["error"] = str(exc)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--threshold", action="store_true")
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for s in cases(args.threshold):
            row = dict(spec=s)
            data["rows"].append(row)
            run(row, Path(tmp)/"plate.step")
            print(s, *(k for k in ("plain", "finished") if "mass" not in row[k]), flush=True)
            args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")

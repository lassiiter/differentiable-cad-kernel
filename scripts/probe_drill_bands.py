"""Static sweep around the boundary of the two-band drilling construction."""

import argparse
from collections import Counter
import json
import math
from pathlib import Path
import tempfile

import cadquery as cq
import torch

from probe_separated_drills import analytical, header, measure, quality, valid
from validate_separated_motion import inputs, model, target, topology


def cases():
    x, _ = next(inputs())
    x[5] = x[13] = 0.
    for angle in (0., .00001, .1, 1., 5., 15., 30., 37., 45., 60., 75., 90., 135., 179.9, 180.):
        yield "angle", angle, x[:19]+[angle], True
    for gap in (.5, .05, .005, .0005, .00005, .000021, .000019, .000002, 0., -.1):
        y = x.copy()
        y[6], y[14] = 8.-y[4]-gap/2, 8.+y[12]+gap/2
        yield "clearance", gap, y, gap > 0.
    for h in (14.95, 15., 15.05):
        y = x.copy()
        y[14] = h
        yield "cap", 15.-h, y, h < 15.
    for h in (7., 8., 8.5, 9., 9.0001):
        y = x.copy()
        y[14] = h
        yield "station", h, y, True


def run(row, path):
    x, order = row["x"], row["order"]
    if row["separated"]:
        # Full through cuts have the same volume under axial translation.
        centered = x.copy()
        centered[6], centered[14] = 4., 12.
        row["target"] = target(centered)["volume"]
    else:
        # Do not apply the sum formula to cap crossing or overlapping tools.
        try:
            ext = cq.Solid.makeCylinder(*x[:2])
            for i in order:
                ext = ext.cut(cq.Solid.makeCylinder(x[4+8*i], 14., (-7., 0., x[6+8*i]), (1., 0., 0.)))
            row["occt"] = dict(valid=ext.isValid(), solids=len(ext.Solids()), volume=ext.Volume(1e-10))
        except Exception as exc:
            row["occt"] = dict(error=repr(exc)[:300])
    p = model(x, order)
    t = p.initial_theta(dtype=torch.float64)
    try:
        v, f, n, a, _, meta = p.forward_with_normals(t, circle_segments=48, height_segments=1,
                                                     mesh_dtype=t.dtype, retain_handle=True)
    except Exception as exc:
        row.update(outcome="capture refused", reason=repr(exc)[:400])
        return
    mesh = row["mesh"] = quality(v.detach(), f, n.detach(), a)
    row["seeding"] = meta.handle.analytical_seeding_stats()
    row["mid"] = int(((v.detach()[:, 2]-8.).abs() < 1e-8).sum())
    try:
        data = meta.handle.export_step_bytes()
        row["shared"] = topology(data, 2)
        path.write_bytes(data)
        shape, = cq.importers.importStep(str(path)).vals()
        goal = row.get("target") or row["occt"]["volume"]
        step = row["step"] = measure(shape, goal)
        ok = (valid(mesh) and analytical(row["seeding"]) and abs(mesh["signed_mm3"]/goal-1.) < .01
              and row["shared"] and step["ok"])
        row["outcome"] = ("pass" if ok else "failed checks") if row["separated"] else "outside accepted"
    except Exception as exc:
        row.update(outcome="exchange error", reason=repr(exc)[:400])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = dict(**header(), cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as folder:
        for kind, value, x, separated in cases():
            for order in ([0, 1], [1, 0]):
                row = dict(kind=kind, value=value, x=x, order=order, separated=separated)
                run(row, Path(folder)/"bands.step")
                result["rows"].append(row)
                print(kind, value, order, row["outcome"], flush=True)
                args.output.write_text(json.dumps(result, allow_nan=False, separators=(",", ":"))+"\n")
    print(Counter(row["outcome"] for row in result["rows"]))

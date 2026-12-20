"""Screen the web between parallel bores on plain and rounded boxes."""

import argparse
from collections import Counter
import hashlib
import json
from math import acos, pi, sqrt
from pathlib import Path
import subprocess
import tempfile

import cadquery as cq
import torch
import solidgrad._solidgrad
from solidgrad import CadBuildError
from probe_double_drilled_rounds import mass, part
from validate_blend_contact import steps
from validate_bore_arrays import motion
from validate_box_fillets import mesh
from validate_drilled_rounds import occt
from validate_opening_replay import measure


GAPS = (.5, .1, .01, .001, .0001, .00001, 0., -.00001, -.0001, -.001, -.01, -.1, -.5)


def plain(x):
    m = solidgrad.Model()
    stock = m.cube(*x[:3])
    for u in (x[5], m.param("u", x[10])):
        stock = stock.difference(m.cylinder(1., 10., segments=48).translate(u, 5., -1.))
    return m.compile(stock)


def describe(solid, expected):
    v = solid.Volume(1e-10)
    return dict(valid=solid.isValid() and len(solid.Solids()) == 1,
                volume=v, volume_rel=abs(v/expected-1),
                curves=dict(Counter(e.geomType() for e in solid.Edges())))


def cases():
    for scope in ("all", "one", "vertical", "plain"):
        for gap in GAPS:
            if scope == "all" or gap <= 0:
                yield scope, gap


def screen(scope, gap, path):
    x = [12., 10., 8., 1.25, 1., 5., 5., 0., 0., 1., 7.+gap, 5.]
    shift = [0., 0., 0.]
    ref = mass(scope, x, shift) if scope != "plain" else dict(mm3=960-16*pi)
    d = 2+gap
    overlap = 2*acos(d/2)-.5*d*sqrt(4-d*d) if d < 2 else 0.
    p = part(scope, x, shift) if scope != "plain" else plain(x)
    params = x if scope != "plain" else [x[10]]
    row = dict(scope=scope, gap=gap, x=x, expected=ref["mm3"]+x[2]*overlap, calls={})
    for name, build in (("capture", lambda: p.capture(params, circle_segments=48)),
                        ("step", lambda: p.export_step(params, path))):
        try:
            build()
            row["calls"][name] = dict(accepted=True)
        except (CadBuildError, solidgrad._solidgrad.SolidGradError) as exc:
            row["calls"][name] = dict(accepted=False, reason=str(exc)[:400])
    if row["calls"]["step"]["accepted"]:
        try:
            solid = cq.importers.importStep(str(path)).val()
            row["step"] = describe(solid, row["expected"])
        except Exception as exc:
            row["import_error"] = repr(exc)[:400]
    if scope != "plain":
        row["occt"] = describe(occt(scope, x, shift), row["expected"])
    if gap <= 0 and row["calls"]["capture"]["accepted"]:
        try:
            t = p.initial_theta(dtype=torch.float64)
            v, f, m, a, *_ = p.forward_with_normals(t, circle_segments=48, mesh_dtype=t.dtype)
            row["display"] = measure(v.detach(), f, m.detach(), a)
        except Exception as exc:
            row["error"] = repr(exc)[:400]
    if gap > 0 and row["calls"]["capture"]["accepted"]:
        try:
            row["mesh"] = mesh(p, ref, 48)
            row["motion"] = motion(row, p, 48, indices=(4, 5, 9, 10),
                                   check_rounding=True, steps=steps(gap))
        except Exception as exc:
            row["error"] = repr(exc)[:400]
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=[])
    with tempfile.TemporaryDirectory() as folder:
        for i, (scope, gap) in enumerate(cases()):
            row = screen(scope, gap, Path(folder)/f"{i}.step")
            data["rows"].append(row)
            args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
            print(scope, gap, row.get("step"), row.get("mesh", {}).get("ok"), row.get("motion"),
                  row.get("error", ""), flush=True)

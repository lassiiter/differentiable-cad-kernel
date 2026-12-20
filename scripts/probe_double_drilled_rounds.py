"""Screen a second independent through-bore before a rigid placement."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

import cadquery as cq
import numpy as np

import solidgrad as dc
import solidgrad._solidgrad
from validate_bore_arrays import motion
from validate_box_fillets import mesh
from validate_drilled_rounds import reference, SCOPES


def part(scope, x, shift, *, variable_shift=False):
    m = dc.Model()
    sx, sy, sz, r, b, u, v, pitch, yaw, b2, u2, v2 = [
        z if scope == "plain" and i == 3 else m.param(f"x{i}", z) for i, z in enumerate(x)
    ]
    stock = m.cube(sx, sy, sz)
    if scope == "one":
        stock = stock.fillet_edges(r, near=(0., 0., 4.))
    elif scope == "vertical":
        stock = stock.fillet_edges(r, direction=(0., 0., 1.))
    elif scope != "plain":
        stock = stock.fillet(r)
    for radius, a, c in ((b, u, v), (b2, u2, v2)):
        stock = stock.difference(m.cylinder(radius, sz+2., segments=48).translate(a, c, -1.))
    if variable_shift:
        shift = [m.param(f"shift{i}", v) for i, v in enumerate(shift)]
    return m.compile(stock.rotate(pitch, 0., 0.).rotate(0., 0., yaw).translate(*shift))


def mass(scope, x, shift):
    q = reference(scope, x[:9], shift)
    h, b = x[2], x[9]
    g = q["gradient"]
    g[2] -= np.pi*b*b
    return dict(mm3=q["mm3"]-np.pi*b*b*h, gradient=g+[-2*np.pi*b*h, 0., 0.])


def screen(row, path):
    scope, x, shift = row["scope"], row["x"], row["shift"]
    ref = row["expected"] = mass(scope, x, shift)
    p = part(scope, x, shift)
    try:
        s = cq.importers.importStep(str(p.export_step(x, path))).val()
        error = abs(s.Volume(1e-9)/ref["mm3"]-1)
        row["step"] = dict(ok=s.isValid() and len(s.Solids()) == 1 and error < 1e-8, volume_rel=error)
    except Exception as exc:
        row["step"] = dict(error=repr(exc)[:480], ok=False)
    try:
        row["mesh"] = mesh(p, ref, row["segments"])
    except Exception as exc:
        row["mesh"] = dict(error=repr(exc)[:480], ok=False)
    row["motion"] = motion(row, p, row["segments"], indices=range(len(x)), check_rounding=True)
    return row["step"]["ok"] and row["mesh"]["ok"] and row["motion"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=[])
    with tempfile.TemporaryDirectory() as folder:
        for scope in SCOPES:
            row = dict(scope=scope, x=[12., 10., 8., 1.25, 1., 4., 5., 23., -31., 1., 8., 5.],
                       shift=[2., -7., 4.], segments=48, ok=False)
            try:
                row["ok"] = screen(row, Path(folder)/f"{scope}.step")
            except Exception as exc:
                row["error"] = repr(exc)[:480]
            data["rows"].append(row)
            args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
            print(scope, row["ok"], row.get("error", ""), flush=True)
    raise SystemExit(int(not all(r["ok"] for r in data["rows"])))

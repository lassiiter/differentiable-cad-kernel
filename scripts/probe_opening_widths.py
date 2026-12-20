"""Stress a fixed material inset over different physical widths."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import torch

import solidgrad as dc
import solidgrad._solidgrad
from validate_opening_replay import measure, replay


def probe(row):
    width = row["width_mm"]
    m = dc.Model()
    cx = m.param("x", width-2.-row["start_mm"])
    stock = m.bicubic_block(width, 10, 8, [2.]*4)
    tool = (m.cylinder(2., 30).translate(cx, 5., -5.) if row["circle"]
            else m.cube(4., 4., 30).translate(cx-2, 3., -5.))
    p = m.compile(stock.difference(tool).rotate(25., 0., -30.))
    x = p.initial_theta(dtype=torch.float64, requires_grad=False)
    y = x+(row["start_mm"]-row["end_mm"])
    a, b = [p.forward_with_normals(u, circle_segments=row["segments"],
                                   mesh_dtype=x.dtype, retain_handle=True) for u in (x, y)]
    for key, mesh in (("start", a), ("finish", b)):
        v, f, n, attrs = mesh[:4]
        row[key] = measure(v, f, n, attrs)
        # Isolate loss from storing positions in f32. This does not
        # invoke either ordinary mesh assembler.
        row[key]["rounded_disagree"] = measure(v.float().double(), f, n, attrs)["disagree"]
    row["forward"] = replay(a, b, y, "near")
    row["reverse"] = replay(b, a, x, "near")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=[])
    for width in (8., 12., 20., 24., 30., 40., 60.):
        for n in (24, 48):
            for circle in (False, True):
                row = dict(width_mm=width, circle=circle, segments=n, start_mm=3.1e-5, end_mm=1.1e-5)
                try:
                    probe(row)
                except Exception as exc:
                    row["error"] = repr(exc)[:400]
                report["rows"].append(row)
                args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")

"""Audit a second separated through cut, keeping single cuts as controls."""

import argparse
import hashlib
import importlib.metadata
import json
from pathlib import Path
import subprocess
import tempfile

import cadquery as cq
import numpy as np
import torch

import solidgrad as dc
import solidgrad._solidgrad
from validate_roof_cuts import moments


def build(stock, tools, x):
    m = dc.Model()
    h = m.param("height", x[0])
    part = (m.cube(12, 10, h) if stock == "cube" else
            m.bicubic_block(12, 10, h, [2. if stock == "raised" else 0.]*4))
    for i, tool in enumerate(tools):
        cx = 3 + i*6
        r = m.param(f"radius{i}", x[1+i])
        cutter = (m.cylinder(r, 30).translate(cx, 5, -5) if tool == "C" else
                  m.cube(2*r, 2*r, 30).translate(cx-r, 5-r, -5))
        part = part.difference(cutter)
    return m.compile(part)


def volume(stock, tools, x):
    lift = 2. if stock == "raised" else 0.
    full = 120*(x[0]+lift/4)
    # The two removed volumes have disjoint supports. Subtract one
    # copy of the uncut block from the sum of the two single cuts.
    return sum(moments([x[0], *([lift]*4), 3+i*6, 5, x[1+i], 0., 0.],
                       tool == "C")[0] for i, tool in enumerate(tools)) - (len(tools)-1)*full


def probe(stock, tools, path):
    x = [8., 1.5, 1.25][:1+len(tools)]
    p = build(stock, tools, x)
    expected = volume(stock, tools, x)
    g = np.array([volume(stock, tools, x + 1e-20j*e).imag/1e-20 for e in np.eye(len(x))])
    row = dict(stock=stock, tools=tools, x=x, mm3=expected, expected_gradient=g.tolist())
    for key, delta in (("step", 0.), ("edit", .2)):
        y = x.copy()
        y[-1] += delta
        try:
            shape = cq.importers.importStep(str(p.export_step(y, path))).val()
            row[key] = dict(valid=shape.isValid(), solids=len(shape.Solids()),
                            volume_rel=abs(shape.Volume(1e-9)/volume(stock, tools, y)-1))
        except Exception as exc:
            row[key] = dict(error=repr(exc)[:400])
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    for segments in (24, 48):
        result = row[str(segments)] = {}
        try:
            v, f, n, a, _, meta = p.forward_with_normals(
                t, circle_segments=segments, mesh_dtype=t.dtype)
            b, c, d = v[f.long()].unbind(1)
            tri = torch.cross(c-b, d-b, dim=1)
            signed = (b*tri).sum()/6
            edges = torch.cat([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]]).long()
            ids = edges[:, 0]*len(v)+edges[:, 1]
            rev = edges[:, 1]*len(v)+edges[:, 0]
            result.update(vertices=len(v), triangles=len(f), census=meta.census,
                          closed=torch.equal(ids.sort().values, rev.sort().values)
                          and len(ids.unique()) == len(ids),
                          disagree=int(((tri[:, None]*n[a.long()]).sum(-1) <= 0).any(1).sum()),
                          mesh_rel=abs(signed.item()/expected-1))
            grad, = torch.autograd.grad(signed, t)
            result.update(gradient=grad.tolist(), gradient_rel=(grad/t.new_tensor(g)-1).abs().tolist())
        except Exception as exc:
            result["error"] = repr(exc)[:400]
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  occt=importlib.metadata.version("cadquery-ocp"), rows=[])
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        for stock in ("cube", "flat", "raised"):
            for tools in ("C", "S", "CC", "SS", "CS", "SC"):
                row = probe(stock, tools, Path(tmp)/"openings.step")
                report["rows"].append(row)
                args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
                print(stock, tools, row["step"], row["48"].get("error", row["48"].get("gradient_rel")),
                      flush=True)

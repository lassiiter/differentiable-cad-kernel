"""Exploratory public API check for centered square and circular through cuts."""

import argparse
import hashlib
import importlib.metadata
import json
import math
from pathlib import Path
import subprocess
import tempfile

import cadquery as cq
import torch

import solidgrad as dc
import solidgrad._solidgrad


def reference(circle, h, lift, a):
    # With equal interior offsets the excess height is
    # 9 lift (1/4 - x²/X²)(1/4 - y²/Y²) in centered coordinates.
    # Moments E[x²]/a² and E[x²y²]/a⁴ for a disk or square.
    c, m2, m22 = (math.pi, 1/4, 1/24) if circle else (4., 1/3, 1/9)
    area = c*a*a
    b = m2*(1/12**2+1/10**2)/4
    d = m22/(12*10)**2
    mean = 1/16-b*a*a+d*a**4
    dh = 120-area
    dl = 30-9*area*mean
    da = -2*c*a*(h+9*lift*(1/16-2*b*a*a+3*d*a**4))
    return h*dh+lift*dl, [dh, dl, da]


def model(circle, x, tool_height=30.):
    m = dc.Model()
    h, lift, a = [m.param(k, v) for k, v in zip(("h", "lift", "half_width"), x)]
    stock = m.bicubic_block(12, 10, h, [lift]*4)
    if circle:
        tool = m.cylinder(a, tool_height).translate(6, 5, -5)
    else:
        tool = m.cube(2*a, 2*a, tool_height).translate(6-a, 5-a, -5)
    return m.compile(stock.difference(tool))


def run(circle, x, path, *, probe=1e-6, tool_height=30.):
    expected, target = reference(circle, *x)
    p = model(circle, x, tool_height)
    row = dict(circle=circle, x=x, expected_mm3=expected, expected_grad=target)
    if tool_height != 30.:
        row.update(probe=probe, tool_height=tool_height)
    try:
        shape = cq.importers.importStep(str(p.export_step(x, path))).val()
        row.update(valid=shape.isValid(), solids=len(shape.Solids()),
                   step_rel=abs(shape.Volume(1e-9)/expected-1))
    except Exception as exc:
        row["step_error"] = repr(exc)[:400]
    for count in (24, 48):
        result = row[str(count)] = {}
        try:
            t = p.initial_theta(dtype=torch.float64, requires_grad=True)
            v, f, n, attr, _, meta = p.forward_with_normals(
                t, circle_segments=count, mesh_dtype=t.dtype, probe_h=probe)
            a, b, c = v[f.long()].unbind(1)
            tri = torch.cross(b-a, c-a, dim=1)
            vol = (a*tri).sum()/6
            result.update(vertices=len(v), census=meta.census, mesh_rel=abs(vol.item()/expected-1),
                          disagree=int(((tri[:, None]*n[attr.long()]).sum(-1) <= 0).any(1).sum()))
            grad, = torch.autograd.grad(vol, t)
            result.update(grad=grad.tolist(), grad_rel=(grad/t.new_tensor(target)-1).abs().tolist())
        except Exception as exc:
            result["error"] = repr(exc)[:400]
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--clearance", action="store_true")
    args = parser.parse_args()
    rows = []
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  occt=importlib.metadata.version("cadquery-ocp"), rows=rows)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        for circle in (False, True):
            tests = [(lift, {}) for lift in (0., 2., -4.)]
            if args.clearance:
                tests = [(2., dict(tool_height=15.00002, probe=step))
                         for step in (1e-4, 1e-6, 1e-8)]
            for lift, options in tests:
                row = run(circle, [8., lift, 2.], Path(tmp)/"cut.step", **options)
                rows.append(row)
                args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
                print(circle, lift, row.get("step_rel", row.get("step_error")), row["48"])

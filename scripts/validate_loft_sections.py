"""Distinguish regular ruled lofts from inverted or pinched sections."""

import argparse
import hashlib
import importlib.metadata
import json
from pathlib import Path
import subprocess
import tempfile

import cadquery as cq
import torch

import solidgrad as dc
import solidgrad._solidgrad


def check(folder, label, order, scale):
    m = dc.Model()
    h = m.param("height", 10.*scale)
    points = [(scale*x, scale*y) for x, y in [(-3., -2.), (3., -2.), (3., 2.), (-3., 2.)]]
    p = m.compile(m.loft([dict(points=points),
                          dict(points=[points[i] for i in order], origin=(0., 0., h))]))
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    # Straight generators imply a quadratic signed section area, so
    # Simpson's rule is exact. The area at mid-height must be positive.
    mid = [((x+points[i][0])/2, (y+points[i][1])/2) for (x, y), i in zip(points, order)]
    area = sum(x*b-y*a for (x, y), (a, b) in zip(mid, mid[1:]+mid[:1]))/2
    regular = area > 0.
    row = dict(case=label, order=order, scale=scale, middle_mm2=area, regular=regular, ok=False)
    if regular:
        section = (48*scale**2+4*area)/6
        volume = section*10*scale
        row.update(expected_mm3=volume, expected_dh=section)
    try:
        v, f, _ = p.forward(t, circle_segments=32, mesh_dtype=torch.float64)
        a, b, c = v[f.long()].unbind(1)
        mesh = (a*torch.cross(b, c, dim=1)).sum()/6
        row["mesh_mm3"] = mesh.item()
        try:
            row["dh"] = torch.autograd.grad(mesh, t)[0].item()
        except dc.SolidGradError as exc:
            row["derivative_error"] = str(exc)
    except dc.CadBuildError as exc:
        row["build_error"] = str(exc)
    try:
        path = p.export_step(t.detach(), folder / "loft.step")
        shape = cq.importers.importStep(str(path)).val()
        row.update(step_valid=shape.isValid(), solids=len(shape.Solids()), step_mm3=shape.Volume(1e-9))
    except dc.CadBuildError as exc:
        row["export_error"] = str(exc)
    except Exception as exc:
        row["transfer_error"] = repr(exc)
    if regular:
        row["ok"] = bool(row.get("step_valid") and row["solids"] == 1 and
                         abs(row["step_mm3"]/volume-1) < 1e-6 and
                         abs(row.get("mesh_mm3", 0)/volume-1) < .01 and
                         abs(row.get("dh", 0)/section-1) < .01)
    else:
        row["ok"] = "build_error" in row and "export_error" in row
    return row


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = []
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  occt=importlib.metadata.version("cadquery-ocp"), rows=rows)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        for scale in (.25, 1., 10.):
            for label, order in [("aligned", [0, 1, 2, 3]), ("quarter", [1, 2, 3, 0]),
                                 ("reversed", [0, 3, 2, 1]), ("half", [2, 3, 0, 1])]:
                rows.append(check(Path(tmp), label, order, scale))
                args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(sum(r["ok"] for r in rows), "/", len(rows))
    return all(r["ok"] for r in rows)


if __name__ == "__main__":
    raise SystemExit(int(not main()))

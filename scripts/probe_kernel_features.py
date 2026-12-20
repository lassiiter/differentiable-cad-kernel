"""Small development screen for basic feature families and repeated cuts."""

import argparse
import hashlib
import importlib.metadata
import json
from math import pi, hypot
from pathlib import Path
import subprocess
import tempfile

import cadquery as cq
import torch

import solidgrad as dc
import solidgrad._solidgrad
from validate_opening_replay import measure, valid
from validate_roof_cuts import moments

FEATURES = ("extrude", "revolve", "loft", "ring", "helix", "fillet", "chamfer",
            "shell", "open", "fillet_drilled", "chamfer_drilled", "open_drilled", "three_bores")
CENTERS = ((3., 3.), (6., 7.), (9., 3.))


def build(name, selector=None):
    m = dc.Model()
    r = m.param("dimension", 1.5)
    if name == "extrude":
        part = m.extrude([(0, 0), (30, 0), (30, r), (r, r), (r, 24), (0, 24)], (0, 0, 12))
    elif name == "revolve":
        part = m.revolve([(r, 0), (6, 0), (6, 12), (r, 12)])
    elif name == "loft":
        def square(s):
            return [(-s, -s), (s, -s), (s, s), (-s, s)]
        part = m.loft([dict(points=square(4)), dict(points=square(r), origin=(0, 0, 12))])
    elif name == "ring":
        part = m.sweep_circle(r, 6)
    elif name == "helix":
        part = m.sweep_helix(r, 6, 9, 18, 2)
    elif name == "three_bores":
        part = m.bicubic_block(12, 10, 8, [2.]*4)
        for x, y in CENTERS:
            part = part.difference(m.cylinder(r, 24).translate(x, y, -4))
    else:
        base = m.cube(30, 24, 12)
        feature = name.split("_")[0]
        if feature == "open":
            part = base.shell_open(r, [selector if selector is not None else {"normal": (0., 0., 1.)}])
        else:
            part = getattr(base, feature)(r)
        if name.endswith("_drilled"):
            part = part.difference(m.cylinder(2., 24).translate(15., 12., -4.))
    return m.compile(part)


def volume(name, r):
    if name == "extrude":
        return 12*r*(54-r)
    if name == "revolve":
        return pi*(36-r*r)*12
    if name == "loft":
        return 16*(16+4*r+r*r)
    if name == "ring":
        return 12*pi*pi*r*r
    if name == "helix":
        return pi*r*r*hypot(24*pi, 18)
    if name == "three_bores":
        stock = [8., 2., 2., 2., 2.]
        full = moments([*stock, 0., 0., 0., 0., 0.], False)[0]
        return sum(moments([*stock, x, y, r, 0., 0.], True)[0] for x, y in CENTERS)-2*full
    x, y, z = 30-2*r, 24-2*r, 12-2*r
    key = name.split("_")[0]
    if key == "fillet":
        value = x*y*z + 2*r*(x*y+y*z+x*z) + pi*r*r*(x+y+z) + 4*pi*r**3/3
    elif key == "chamfer":
        # Twelve triangular prisms shortened by the eight plane corner cuts.
        value = 8640 - 2*(30+24+12)*r*r + 16*r**3/3
    elif key == "shell":
        value = 8640 - x*y*z
    else:
        value = 8640 - x*y*(12-r)
    if name.endswith("_drilled"):
        value -= 4*pi*(r if key == "open" else 12)
    return value


def inspect(name, path, selector=None):
    p = build(name, selector)
    row = {}
    for r in (1.5, 1.6):
        data = dict(expected_mm3=float(volume(name, r)))
        row["initial" if r == 1.5 else "edit"] = data
        try:
            exported = p.export_step([r], path)
            solid = cq.importers.importStep(str(exported)).val()
            actual = solid.Volume(1e-9)
            data.update(valid=solid.isValid(), solids=len(solid.Solids()), volume_mm3=actual,
                        relative=abs(actual/data["expected_mm3"]-1))
            data["ok"] = data["valid"] and data["solids"] == 1 and data["relative"] < 1e-6
        except Exception as e:
            data.update(error=repr(e)[:400], ok=False)

    grad = float(volume(name, 1.5+1e-20j).imag/1e-20)
    row["expected_mm2"] = grad
    for n in (48, 96):
        result = row[str(n)] = dict(ok=False)
        try:
            t = p.initial_theta(dtype=torch.float64, requires_grad=True)
            v, f, normals, attrs, *_ = p.forward_with_normals(
                t, circle_segments=n, mesh_dtype=t.dtype, retain_handle=True)
            result.update(measure(v.detach(), f, normals.detach(), attrs))
            a, b, c = v[f.long()].unbind(1)
            vol = (a*torch.cross(b, c, dim=1)).sum()/6
            g = float(torch.autograd.grad(vol, t)[0][0])
            result.update(gradient_mm2=g, grad_rel=abs(g/grad-1),
                          volume_rel=abs(float(vol.detach())/row["initial"]["expected_mm3"]-1))
            result["ok"] = valid(result) and max(result["volume_rel"], result["grad_rel"]) < .01
        except Exception as e:
            result["error"] = repr(e)[:400]
    row["ok"] = all(row[key]["ok"] for key in ("initial", "edit", "96"))
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--selectors", action="store_true", help="compare five references to the same top face")
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  occt=importlib.metadata.version("cadquery-ocp"), rows=[])
    cases = [(name, None) for name in FEATURES]
    if args.selectors:
        normal = dict(normal=(0., 0., 1.))
        point = dict(point=(15., 12., 12.))
        cases = [(name, selector) for name in ("open", "open_drilled")
                 for selector in (normal, dict(name="cube:top"), point, point | normal, dict(name="n0:top"))]
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        for name, selector in cases:
            try:
                row = dict(feature=name, **inspect(name, Path(tmp)/(name+".step"), selector))
            except Exception as e:
                row = dict(feature=name, ok=False, error=repr(e)[:400])
            if selector is not None:
                row["selector"] = selector
            report["rows"].append(row)
            print(name, row["ok"], row.get("error", ""), flush=True)
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in report["rows"])))

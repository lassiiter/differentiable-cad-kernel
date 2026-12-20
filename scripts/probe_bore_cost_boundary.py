"""Probe two-bore layout and volume derivatives at the published cost half steps."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import subprocess

import numpy as np
import torch

import solidgrad as dc
import solidgrad._solidgrad
from validate_bore_correspondence import CONFIRMATION, layouts
from validate_diagonal_bores import pair
from validate_opening_replay import measure, replay, valid
from validate_paired_squares import reference


def stocks():
    x = list(layouts(True, CONFIRMATION))[4]
    x[7] = 132.5/64
    yield "large", 7, x
    for angle in (45, -45):
        yield f"small{angle:+}", 10, [8., 2., 2., 2., 2., *pair(.0005, angle, (2., 38.5/64)), 24., -37.]


def model(x, scale, reverse):
    m = dc.Model()
    names = "h a b c d x1 y1 r1 x2 y2 r2 rx rz".split()
    p = [m.param(k, v) for k, v in zip(names, x, strict=True)]
    part = m.bicubic_block(12*scale, 10*scale, p[0], p[1:5])
    for start in ((8, 5) if reverse else (5, 8)):
        u, v, r = p[start:start+3]
        part = part.difference(m.cylinder(r, 30*scale).translate(u, v, -5*scale))
    return m.compile(part.rotate(p[-2], 0, 0).rotate(0, 0, p[-1]))


def check(row, x, param):
    scale = row["scale"]
    # Integrate at original size. Volume scales as s^3, dV/dr as s^2.
    direction = np.eye(13)[param]
    expected = reference(x+1e-20j*direction, "both")[0]
    exact = float(expected.imag*scale**2/1e-20)
    values = [v*scale for v in x[:-2]]+x[-2:]
    p = model(values, scale, row["reverse"])
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=24, mesh_dtype=u.dtype, retain_handle=True)

    base = sample(t)
    v, f, n, a, _, _ = base
    i, j, k = v[f.long()].unbind(1)
    volume = (i*torch.cross(j, k, dim=1)).sum()/6
    native = float(torch.autograd.grad(volume, t)[0][param])
    row.update(x=values, param=param, exact_mm3=float(expected.real*scale**3), exact_mm2=exact,
               native_mm2=native, base=measure(v.detach(), f, n.detach(), a),
               layout=hashlib.sha256(f.numpy().tobytes()+a.numpy().tobytes()).hexdigest(), probes=[])
    ok = valid(row["base"]) and abs(native/exact-1) < .01
    for delta in (1e-5*scale, 5e-6*scale):
        results = {}
        for name, sign in (("plus", 1), ("minus", -1)):
            edit = t.detach().clone()
            edit[param] += sign*delta
            fresh = sample(edit)
            result = replay(base, fresh, edit, "control")
            result["fresh"] = measure(*fresh[:4])
            results[name] = result
            ok &= valid(result["fresh"]) and result["same_signature"] and result["ok"]
        probe = dict(delta_mm=delta, **results)
        for key in ("fresh", "mesh"):
            if all(key in r for r in results.values()):
                plus, minus = (results[d][key]["signed_mm3"] for d in ("plus", "minus"))
                grad = (plus-minus)/(2*delta)
                probe["frozen_mm2" if key == "mesh" else "fresh_mm2"] = grad
                ok &= abs((grad-native)/exact) < 1e-6 and abs(grad/exact-1) < .01
            else:
                ok = False
        row["probes"].append(probe)
    return bool(ok)


def run(output):
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=[])
    for (name, param, initial), scale, posed, reverse in itertools.product(
            stocks(), (.5, 1., 2.), (False, True), (False, True)):
        group = []
        for offset in (-2e-5, -2e-6, 0., 2e-6, 2e-5):
            x = initial.copy()
            if not posed:
                x[-2:] = [0., 0.]
            x[param] += offset
            row = dict(case=name, scale=scale, posed=posed, reverse=reverse,
                       offset_mm=offset*scale, ok=False)
            try:
                row["ok"] = check(row, x, param)
            except Exception as exc:
                row["error"] = repr(exc)[:400]
            group.append(row)
        print(name, scale, posed, reverse, sum(r["ok"] for r in group), "of 5",
              len({r.get("layout") for r in group}), "layouts", flush=True)
        report["rows"].extend(group)
        output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    return all(r["ok"] for r in report["rows"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    raise SystemExit(int(not run(parser.parse_args().output)))

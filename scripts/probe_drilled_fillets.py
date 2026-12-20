"""Compare rounded stock before and after a through-cut well clear of the blend."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import subprocess
import tempfile

import cadquery as cq
import numpy as np
import torch

import solidgrad as dc
import solidgrad._solidgrad
from probe_box_blends import analytic
from validate_opening_replay import measure, valid


def program(scope, x):
    m = dc.Model()
    r, bore, u = [m.param(name, value) for name, value in zip(("radius", "bore", "u"), x)]
    box = m.cube(12., 10., 8.)
    if scope == "all":
        box = box.fillet(r)
    elif scope == "vertical":
        box = box.fillet_edges(r, direction=(0., 0., 1.))
    else:
        box = box.fillet_edges(r, near=(0., 0., 4.))
    return m.compile(box.difference(m.cylinder(bore, 10., segments=48).translate(u, 5., -1.)))


def evaluate(scope, x, path):
    p = program(scope, x)
    r, b, u = x
    expected = analytic("fillet", scope, r)-np.pi*b*b*8
    result = dict(scope=scope, x=x, expected=float(expected))
    try:
        q = result["exchange"] = dict(ok=False)
        s = cq.importers.importStep(str(p.export_step(x, path))).val()
        q.update(valid=s.isValid(), solids=len(s.Solids()), faces=len(s.Faces()),
                 cylinders=sum(f.geomType() == "CYLINDER" for f in s.Faces()),
                 circles=sum(e.geomType() == "CIRCLE" for e in s.Edges()), volume=s.Volume(1e-9))
        q["ok"] = bool(q["valid"] and q["solids"] == 1 and abs(q["volume"]/expected-1) < 1e-8)
    except Exception as exc:
        q["error"] = repr(exc)[:360]
    try:
        q = result["capture"] = dict(ok=False)
        t = p.initial_theta(dtype=torch.float64, requires_grad=True)
        v, f, m, a, _, meta = p.forward_with_normals(t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
        q["mesh"] = measure(v.detach(), f, m.detach(), a)
        q["relative"] = float(abs(q["mesh"]["signed_mm3"]/expected-1))
        q["seeding"] = meta.handle.analytical_seeding_stats()
        first, second, third = v[f.long()].unbind(1)
        g, = torch.autograd.grad((first*torch.cross(second, third, dim=1)).sum()/6, t)
        q["gradient"] = g.tolist()
        slope = analytic("fillet", scope, r+1e-20j).imag/1e-20
        q["expected"] = [slope, float(-16*np.pi*b), 0.]
        q["scaled"] = (abs(g.numpy()-q["expected"])/np.maximum(1., np.abs(q["expected"]))).tolist()
        q["ok"] = valid(q["mesh"]) and max(q["relative"], *q["scaled"]) < .01
    except Exception as exc:
        q["error"] = repr(exc)[:360]
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as folder:
        for i, (scope, r) in enumerate(itertools.product(("one", "vertical", "all"), (.25, 1.25, 2.5))):
            row = evaluate(scope, [r, 1.5, 6.2], Path(folder)/f"cut{i}.step")
            data["rows"].append(row)
            args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")
            print(scope, r, row["exchange"]["ok"], row["capture"]["ok"], flush=True)
    raise SystemExit(int(not all(r["exchange"]["ok"] and r["capture"]["ok"] for r in data["rows"])))

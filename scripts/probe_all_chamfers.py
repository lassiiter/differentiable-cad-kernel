"""Check all-edge box chamfers against the triangular-corner construction."""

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
from validate_opening_replay import measure
from validate_selective_chamfers import compare, matrix, RESOLUTIONS, static


def cases():
    stock = [(12., 10., 8.), (10., 10., 10.), (20., 8., 6.)]
    poses = [(0.,)*5, (23., -31., 2., -7., 4.)]
    for dims, pose, fraction in itertools.product(stock, poses, (.05, .3, .4875, .5, .500125)):
        yield [*dims, fraction*min(dims), *pose], fraction >= .5


def predicted(x):
    size, d = np.array(x[:3]), x[3]
    # Core, face slabs, edge prisms, then eight corner tetrahedra.
    a, b, c = size-2*d
    volume = a*b*c + 2*d*(a*b+b*c+a*c) + 2*d*d*(a+b+c) + 8*d**3/6
    gradient = np.zeros(len(x))
    gradient[:3] = size.prod()/size - 2*d*d
    gradient[3] = -4*d*size.sum()+16*d*d
    points = []
    for corner in itertools.product((0., 1.), repeat=3):
        v = np.array(corner)
        for wall in np.eye(3):
            points.append(size*v + (1-2*v)*d*(1-wall))
    rotation = matrix(x)
    return dict(mm3=volume, center_mm=(rotation @ (size/2)+x[6:]).tolist(), faces=26,
                vertices_mm=(np.array(points) @ rotation.T+x[6:]).tolist(), gradient=gradient.tolist())


def model(x, method="chamfer"):
    m = dc.Model()
    t = [m.param(f"x{i}", v) for i, v in enumerate(x)]
    box = m.cube(*t[:3]).rotate(t[4], 0., 0.).rotate(0., 0., t[5]).translate(*t[6:])
    return m.compile(getattr(box, method)(t[3]))


def evaluate(row, path):
    x = row["x"]
    p = model(x, row.get("method", "chamfer"))
    if row["refuse"]:
        for k, action in (("capture", lambda: p.capture(x)), ("step", lambda: p.export_step(x, path))):
            try:
                result = action()
            except dc.CadBuildError as exc:
                row[k] = dict(ok=True, error=str(exc)[:400])
                continue
            q = row[k] = dict(ok=False, accepted=True)
            try:
                if k == "step":
                    body = cq.importers.importStep(str(result)).val()
                    q.update(valid=body.isValid(), solids=len(body.Solids()), faces=len(body.Faces()),
                             mm3=body.Volume(1e-9))
                else:
                    t = p.initial_theta(dtype=torch.float64)
                    q["mesh"] = measure(*p.forward_with_normals(t, mesh_dtype=t.dtype)[:4])
            except Exception as exc:
                q["inspection_error"] = repr(exc)[:420]
        return row["capture"]["ok"] and row["step"]["ok"]

    good = True
    for name, shift in (("nominal", 0.), ("edited", -.01)):
        y = x.copy()
        y[3] += shift
        expected = predicted(y)
        ref = cq.Workplane("XY").box(*y[:3], centered=(False, False, False)).edges().chamfer(y[3]).val()
        ref = ref.rotate((0, 0, 0), (1, 0, 0), y[4]).rotate((0, 0, 0), (0, 0, 1), y[5]).translate(tuple(y[6:]))
        q = row[name] = dict(expected=expected, occt=compare(ref, expected))
        try:
            step = p.export_step(y, path)
            q["dcad"] = compare(cq.importers.importStep(str(step)).val(), expected)
        except Exception as exc:
            q["dcad"] = dict(ok=False, error=repr(exc)[:420])
        good = good and q["occt"]["ok"] and q["dcad"]["ok"]
    for n in RESOLUTIONS:
        try:
            row[str(n)] = static(p, row["nominal"]["expected"], n)
        except Exception as exc:
            row[str(n)] = dict(ok=False, error=repr(exc)[:420])
        good = good and row[str(n)]["ok"]
    return good


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as folder:
        for j, (x, refuse) in enumerate(cases()):
            row = dict(id=j, x=x, refuse=refuse)
            try:
                row["ok"] = evaluate(row, Path(folder)/f"case{j}.step")
            except Exception as exc:
                row.update(ok=False, error=repr(exc)[:420])
            data["rows"].append(row)
            print(j, refuse, row["ok"], row.get("error", ""), flush=True)
            args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["rows"])))

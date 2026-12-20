"""Whole-box roundovers, including local edits before the fillet operation."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import random
import subprocess
import tempfile

import cadquery as cq
import numpy as np
import torch

import solidgrad._solidgrad
from probe_all_chamfers import cases, model, predicted, RESOLUTIONS
from validate_all_chamfers import cost
from validate_bore_arrays import analytical, motion
from validate_opening_replay import measure, valid
from validate_selective_chamfers import compare
from probe_fillet_refinement import volume

SEED = 256901
METHODS = ("fillet", "fillet_edges")


def fixtures(reserved):
    if not reserved:
        yield from cases()
        return
    rng = random.Random(SEED)
    for _ in range(20):
        size = [rng.uniform(6., 20.) for _ in range(3)]
        d = min(size)*rng.uniform(.04, .495)
        pose = [rng.uniform(-55., 55.) for _ in range(2)] + [rng.uniform(-10., 10.) for _ in range(3)]
        yield [*size, d, *pose], False
        for extra in (0., .001):
            yield [*size, min(size)/2+extra, *pose], True


def inputs(mode, reserved):
    for j, (x, refuse) in enumerate(fixtures(reserved)):
        if mode != "static" and refuse:
            continue
        for method in METHODS:
            for n in (RESOLUTIONS if mode == "motion" else (None,)):
                yield dict(id=j, x=x, refuse=refuse, method=method, segments=n)


def expected(x):
    def formula(y):
        r = y[3]
        a, b, c = y[:3]-2*r
        return a*b*c + 2*r*(a*b+b*c+a*c) + np.pi*r*r*(a+b+c) + 4*np.pi*r**3/3

    # Tangency vertices, center and face count match the chamfer case.
    q = predicted(x)
    q["mm3"] = float(formula(np.array(x)))
    q["gradient"] = [formula(np.array(x)+1e-20j*e).imag/1e-20 for e in np.eye(len(x))]
    return q


def exchange(body, target):
    q = compare(body, target)
    q["kinds"] = dict(Counter(f.geomType() for f in body.Faces()))
    q["ok"] = (q["valid"] and q["kinds"] == {"PLANE": 6, "CYLINDER": 12, "SPHERE": 8}
               and q["vertices"] == 24 and q["edges"] == 48 and q["vertex_mm"] < 1e-6
               and q["center_mm"] < 1e-6 and q["volume_rel"] < 1e-8)
    return q


def mesh(p, target, n):
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, m, a, _, meta = p.forward_with_normals(t, circle_segments=n, mesh_dtype=t.dtype, retain_handle=True)
    q = dict(mesh=measure(v.detach(), f, m.detach(), a), rounded=measure(v.detach().float().double(), f, m.detach(), a))
    mass = volume(v, f)
    try:
        q["seeding"] = meta.handle.analytical_seeding_stats()
        g, = torch.autograd.grad(mass, t)
        grad = np.array(target["gradient"])
        q["gradient"] = g.tolist()
        q["scaled"] = (abs(g.numpy()-grad)/np.maximum(abs(grad), 1.)).tolist()
        q["volume_rel"] = abs(mass.item()/target["mm3"]-1)
        q["ok"] = (valid(q["mesh"]) and valid(q["rounded"]) and analytical(q["seeding"])
                   and (n < 48 or max(q["volume_rel"], max(q["scaled"])) < .01))
    except Exception as exc:
        q.update(ok=False, error=repr(exc)[:480])
    return q


def static(row, p, path):
    x = row["x"]
    if row["refuse"]:
        for name, action in (("capture", lambda: p.capture(x)), ("step", lambda: p.export_step(x, path))):
            try:
                action()
                row[name] = dict(ok=False, accepted=True)
            except solidgrad.CadBuildError as exc:
                row[name] = dict(ok=True, error=str(exc)[:420])
        return row["step"]["ok"] and row["capture"]["ok"]
    good = True
    for label, shift in (("nominal", 0.), ("edited", -.01)):
        y = x.copy()
        y[3] += shift
        target = expected(y)
        q = row[label] = dict(expected=target)
        try:
            ref = cq.Workplane("XY").box(*y[:3], centered=(False, False, False)).edges().fillet(y[3]).val()
            ref = ref.rotate((0,0,0), (1,0,0), y[4]).rotate((0,0,0), (0,0,1), y[5]).translate(tuple(y[6:]))
            q["occt"] = exchange(ref, target)
        except Exception as exc:
            q["occt"] = dict(ok=False, error=repr(exc)[:420])
        try:
            step = p.export_step(y, path)
            q["dcad"] = exchange(cq.importers.importStep(str(step)).val(), target)
        except Exception as exc:
            q["dcad"] = dict(ok=False, error=repr(exc)[:420])
        good = good and q["occt"]["ok"] and q["dcad"]["ok"]
    for n in RESOLUTIONS:
        try:
            row[str(n)] = mesh(p, row["nominal"]["expected"], n)
        except Exception as exc:
            row[str(n)] = dict(ok=False, error=repr(exc)[:420])
        good = good and row[str(n)]["ok"]
    return good


def run(args):
    data = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                cadquery=cq.__version__, seed=SEED if args.reserved else None, mode=args.mode)
    rows = []
    if args.output.exists():
        previous = json.loads(args.output.read_bytes())
        rows = previous.pop("rows")
        if previous != data:
            raise ValueError("different run")
    with tempfile.TemporaryDirectory() as folder:
        for i, r in enumerate(inputs(args.mode, args.reserved)):
            if i < len(rows):
                if not all(rows[i][k] == v for k, v in r.items()):
                    raise ValueError("different inputs")
                continue
            try:
                p = model(r["x"], r["method"])
                if args.mode == "static":
                    r["ok"] = static(r, p, Path(folder)/f"{i}.step")
                elif args.mode == "cost":
                    r["ok"] = cost(r, p)
                else:
                    r["ok"] = motion(r, p, r["segments"], indices=range(9), check_rounding=True)
            except Exception as exc:
                r.update(ok=False, error=repr(exc)[:420])
            rows.append(r)
            tmp = args.output.with_suffix(".tmp")
            tmp.write_text(json.dumps(dict(**data, rows=rows), allow_nan=False, separators=(",", ":"))+"\n")
            tmp.replace(args.output)
            print(r["id"], r["method"], r["segments"], r["ok"], r.get("error", ""), flush=True)
    return all(r["ok"] for r in rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--mode", choices=("static", "motion", "cost"), default="static")
    parser.add_argument("--reserved", action="store_true")
    raise SystemExit(int(not run(parser.parse_args())))

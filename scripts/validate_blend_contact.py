"""Check exact-mode bores at and across the boundary of a quarter cylinder."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import random
import subprocess
import tempfile
from time import perf_counter_ns

import cadquery as cq
import numpy as np
import solidgrad as dc
import solidgrad._solidgrad

from probe_drilled_motion import part
from probe_rounded_clearance import OFFSETS, target
from validate_bore_arrays import motion, RESOLUTIONS, STEPS
from validate_box_fillets import mesh
from validate_drilled_rounds import occt, reference, compare

SEED = 596213


def inputs(reserved):
    draw = random.Random(SEED).uniform
    for i in range(24 if reserved else len(OFFSETS)*2):
        if reserved:
            w, r, b = draw(10., 18.), draw(1.8, 2.8), draw(.65, 1.15)
            gap = (-1)**i * 10**draw(-5., -1.)
            angles = [draw(-45., 45.) for _ in range(2)]
            shift = [draw(-5., 5.) for _ in range(3)]
        else:
            w, r, b = (10., 16.)[i//len(OFFSETS)], 2.5, 1.
            gap = OFFSETS[i % len(OFFSETS)]
            angles, shift = [0., 0.], [0., 0., 0.]
        yield dict(id=i, x=[12., w, 8., r, b, r+b+gap, w/2, *angles], gap=gap, shift=shift)


def steps(gap):
    scale = min(1., gap/(10*max(STEPS)))
    return tuple(step*scale for step in STEPS)


def cases(mode, reserved):
    for row in inputs(reserved):
        if mode == "motion":
            if row["gap"] > 0:
                for n in RESOLUTIONS:
                    yield dict(**row, segments=n)
        else:
            yield row


def support(f):
    if f.geomType() == "PLANE":
        p, n = np.array(f.Center().toTuple()), np.array(f.normalAt().toTuple())
        return lambda pts: abs((pts-p) @ n)
    if f.geomType() == "CYLINDER":
        c = f._geomAdaptor().Cylinder()
        p, a = np.array(c.Location().Coord()), np.array(c.Axis().Direction().Coord())
        return lambda pts: abs(np.linalg.norm(np.cross(pts-p, a), axis=1)-c.Radius())
    s = f._geomAdaptor().Sphere()
    p = np.array(s.Location().Coord())
    return lambda pts: abs(np.linalg.norm(pts-p, axis=1)-s.Radius())


def inspect(solid, row, *, single=True):
    x, g = row["x"], row["gap"]
    faces = [(f, f.Edges(), support(f)) for f in solid.Faces()]
    edges = solid.Edges()
    volumes = solid.Volume(1e-10)
    info = dict(valid=solid.isValid() and len(solid.Solids()) == 1,
                volume=volumes, volume_rel=abs(volumes/row["expected"]-1),
                curves=dict(Counter(e.geomType() for e in edges)), faces=len(faces), edges=len(edges))
    errors = []
    for edge in edges:
        xyz = np.array([p.toTuple() for p in edge.positions(np.linspace(0., 1., 17))])
        adjacent = [(f.geomType(), float(np.max(dist(xyz)))) for f, perimeter, dist in faces
                    if any(other.isSame(edge) for other in perimeter)]
        errors.append(dict(curve=edge.geomType(), support=adjacent))
    info["trims"] = errors
    info["max_mm"] = max(v for e in errors for _, v in e["support"])
    if single and g > 0:
        ref = reference("all", x, row["shift"])
        info["clear"] = compare(solid, "all", ref, x, row["shift"])
    info["ok"] = bool(info["valid"] and info["max_mm"] < 1e-6 and info["volume_rel"] < 1e-8
                      and (not single or g <= 0 or info["clear"]["ok"]))
    return info


def trial(p, x, path):
    calls = {}
    for name, build in (("capture", lambda: p.capture(x, circle_segments=48)),
                        ("step", lambda: p.export_step(x, path))):
        t = perf_counter_ns()
        try:
            result = build()
            q = dict(accepted=True)
        except (dc.CadBuildError, solidgrad._solidgrad.SolidGradError) as exc:
            q = dict(accepted=False, reason=str(exc)[:300])
        q["ms"] = (perf_counter_ns()-t)/1e6
        if name == "capture" and q["accepted"]:
            q["vertices"] = result.num_vertices
        calls[name] = q
    return calls


def evaluate(row, mode, path):
    x, gap = row["x"], row["gap"]
    p = part("all", x, row["shift"])
    if mode == "motion":
        return motion(row, p, row["segments"], indices=range(9), check_rounding=True, steps=steps(gap))
    if mode == "cost":
        trials = row["trials"] = [trial(p, x, path) for _ in range(6)]
        return all(r[name]["accepted"] == (gap > 0) for r in trials for name in ("capture", "step"))
    row["expected"] = target(gap, x[1], x[3], x[4])
    row["calls"] = trial(p, x, path)
    accepted = row["calls"]["step"]["accepted"]
    if accepted:
        row["dcad"] = inspect(cq.importers.importStep(str(path)).val(), row)
    row["occt"] = inspect(occt("all", x, row["shift"]), row)
    if gap <= 0:
        return not accepted and not row["calls"]["capture"]["accepted"]
    for n in RESOLUTIONS:
        row[str(n)] = mesh(p, reference("all", x, row["shift"]), n)
    return accepted and row["calls"]["capture"]["accepted"] and row["dcad"]["ok"] and row["occt"]["ok"] and all(
        row[str(n)]["ok"] for n in RESOLUTIONS)


def run(args, *, generate=cases, test=evaluate, seed=SEED):
    meta = dict(mode=args.mode, seed=seed if args.reserved else None, cadquery=cq.__version__,
                revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest())
    rows = []
    if args.output.exists():
        prev = json.loads(args.output.read_bytes())
        rows = prev.pop("rows")
        if prev != meta:
            raise ValueError("changed binary or settings")
    with tempfile.TemporaryDirectory() as folder:
        for i, row in enumerate(generate(args.mode, args.reserved)):
            if i < len(rows):
                if any(rows[i][k] != v for k, v in row.items()):
                    raise ValueError("changed inputs")
                continue
            try:
                row["ok"] = test(row, args.mode, Path(folder)/f"{i}.step")
            except Exception as exc:
                row.update(ok=False, error=repr(exc)[:480])
            rows.append(row)
            tmp = args.output.with_suffix(".tmp")
            tmp.write_text(json.dumps(dict(**meta, rows=rows), allow_nan=False, separators=(",", ":"))+"\n")
            tmp.replace(args.output)
            print(i, row["ok"], row.get("error", ""), flush=True)
    return all(r["ok"] for r in rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--mode", choices=("static", "motion", "cost"), default="static")
    parser.add_argument("--reserved", action="store_true")
    raise SystemExit(0 if run(parser.parse_args()) else 1)

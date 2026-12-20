"""Recover one cylinder radius from a calibrated volume and known ring dimensions."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess
import tempfile
import time

import cadquery as cq
import torch

import solidgrad._solidgrad
from validate_coaxial_torus import metrics, program, reference


def measurements(reserved, subtract=False):
    # Known dimensions and pose are separate from the withheld tool radius.
    if not reserved:
        for u in (-.885, -.5, 0., .5, .75):
            yield (5., 2., 5., 33., -24., .5, 17.), 5. + 2*u
        return
    rng = random.Random(819534 if subtract else 352631)
    for _ in range(12):
        r = rng.uniform(.5, 8.)
        R = r*rng.uniform(1.4, 6.)
        yield (R, r, R, rng.uniform(-75, 75), rng.uniform(-75, 75),
               r*rng.uniform(-.75, .75), rng.uniform(-150, 150)), R+r*rng.uniform(-.9, .8)


def solve(p, known, measured, extrapolate, subtract=False):
    """Bracketed Newton solve on the same prior for every observation."""
    R, r, c, *pose = known
    low, high = R-.95*r, R+.85*r
    sign = -1 if subtract else 1
    history = []
    start = time.perf_counter()
    for _ in range(16):
        t = torch.tensor([R, r, c, *pose], dtype=torch.float64, requires_grad=True)

        def volume(n):
            v, f, _ = p.forward(t, circle_segments=n, mesh_dtype=torch.float64)
            a, b, d = v[f.long()].unbind(1)
            return (a*torch.cross(b, d, dim=1)).sum()/6

        value = volume(64)
        if extrapolate:
            # For equal row and column counts the leading error is O(n^-2).
            value = (4*value-volume(32))/3
        residual = value.item()-measured
        derivative = torch.autograd.grad(value, t)[0][2].item()
        history.append([c, residual/measured, derivative])
        if not (math.isfinite(residual) and math.isfinite(derivative) and sign*derivative > 0):
            raise ValueError("nonfinite or nonmonotone estimate")
        if abs(residual) <= 1e-10*measured:
            break
        if sign*residual > 0:
            high = c
        else:
            low = c
        proposal = c-residual/derivative
        if len(history) < 16:
            c = proposal if low < proposal < high else (low+high)/2
    return dict(radius=c, history=history, ms=1000*(time.perf_counter()-start),
                converged=abs(history[-1][1]) <= 1e-10)


def validate(row, p, known, truth, folder, subtract=False):
    R, r, _, *pose = known
    fitted = row["radius"]
    row["relative_to_tube"] = abs(fitted-truth)/r
    for name, change in [("fit", 0.), ("edit", .05*r)]:
        x = (R, r, fitted+change, *pose)
        path = p.export_step(x, folder / (name + ".step"))
        shape = cq.importers.importStep(str(path)).val()
        result = metrics(shape, x, subtract)
        expected = reference((R, r, truth+change, *pose), subtract)[0]
        result["target_volume_rel"] = abs(shape.Volume(1e-9)/expected-1)
        row[name] = result
    row["ok"] = (row["converged"] and row["relative_to_tube"] < 1e-4
                 and row["fit"]["ok"] and row["edit"]["ok"])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--reserved", action="store_true")
    parser.add_argument("--subtract", action="store_true")
    args = parser.parse_args()
    rows = []
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  reserved=args.reserved, rows=rows)
    if args.subtract:
        report["operation"] = "difference"
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        for known, truth in measurements(args.reserved, args.subtract):
            measured = reference((*known[:2], truth, *known[3:]), args.subtract)[0]
            p = program(known, False, args.subtract)
            for extrapolate in (False, True):
                row = dict(initial=known, truth=truth, measured=measured, extrapolate=extrapolate, ok=False)
                try:
                    row.update(solve(p, known, measured, extrapolate, args.subtract))
                    validate(row, p, known, truth, Path(tmp), args.subtract)
                except Exception as exc:
                    row.update(error=repr(exc))
                rows.append(row)
                args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    for mode in (False, True):
        group = [row for row in rows if row["extrapolate"] == mode]
        print("two grids" if mode else "one grid", sum(r["ok"] for r in group), "/", len(group))
    return all(row["ok"] for row in rows if row["extrapolate"])


if __name__ == "__main__":
    raise SystemExit(int(not main()))

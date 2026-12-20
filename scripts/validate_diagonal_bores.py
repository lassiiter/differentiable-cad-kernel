"""Diagonal bore protocol. Keep reserved stock out of development runs."""

import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path
import random
import subprocess
import tempfile

import torch

import solidgrad._solidgrad
from probe_square_separation import probe
from validate_mixed_openings import run
from validate_opening_replay import measure, replay, valid
from validate_paired_squares import model

SEED = 864259


def pair(gap, angle, radii=(1.5, 1.25), center=(6., 5.)):
    distance = sum(radii) + gap
    t = math.radians(angle)
    x, y = center
    a, b = distance * math.cos(t)/2, distance * math.sin(t)/2
    return [x-a, y-b, radii[0], x+a, y+b, radii[1]]


def layouts(reserved, seed):
    if not reserved:
        yield [8., 2., 2., 2., 2., *pair(.5, 45), 0., 0.]
        yield [8., 0., 0., 0., 0., *pair(.3, -45, (1.3, 1.3)), 0., 0.]
        yield [7.5, -1., 1.2, .3, -1.8, *pair(.25, -41, (1.1, 1.4)), 24., -37.]
        return
    rng = random.Random(seed)
    for i in range(16):
        stock = [rng.uniform(6, 10), *(rng.uniform(-2, 2) for _ in range(4))]
        pose = [rng.uniform(-55, 55) for _ in range(2)]
        center = [v+rng.uniform(-.5, .5) for v in (6., 5.)]
        radii = [rng.uniform(1.05, 1.5) for _ in range(2)]
        gap = rng.uniform(.25, .55)
        angle = rng.uniform(40, 50) * (-1 if i % 2 else 1)
        yield [*stock, *pair(gap, angle, radii, center), *pose]


def crossing(row):
    # Move through the old +X projected gap threshold in both directions.
    p = model(row["x"], row["reverse"], disk="both")
    t = p.initial_theta(dtype=torch.float64, requires_grad=False)
    dt = torch.zeros_like(t)
    dt[8] = 2e-5
    a, b = [p.forward_with_normals(u, circle_segments=row["segments"], mesh_dtype=t.dtype,
                                   retain_handle=True) for u in (t-dt, t+dt)]
    row.update(start=measure(*a[:4]), finish=measure(*b[:4]),
               forward=replay(a, b, t+dt, "band"), reverse_edit=replay(b, a, t-dt, "band"))
    return (valid(row["start"]) and valid(row["finish"])
            and all(row[k]["ok"] and row[k]["same_signature"] for k in ("forward", "reverse_edit")))


def controls(output, transitions):
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=[])
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        for sign, reverse in itertools.product((1, -1), (False, True)):
            def stock(features):
                return [8., 2., 2., 2., 2., *features, 24., -37.]

            if transitions:
                for n in (24, 48):
                    x = stock([4.625, 5.-sign, 1.5, 7.37501, 5.+sign, 1.25])
                    row = dict(x=x, segments=n, reverse=reverse, ok=False)
                    try:
                        row["ok"] = crossing(row)
                    except Exception as exc:
                        row["error"] = repr(exc)[:400]
                    report["rows"].append(row)
            else:
                for name, gap in (("overlap", -.1), ("touch", 0.), ("submargin", 5e-6),
                                  ("near", 2e-5), ("thin", .1)):
                    x = stock(pair(gap, sign*45))
                    row = probe(x, name, Path(tmp)/"pair.step", "both", reverse)
                    row["gap_mm"] = gap
                    report["rows"].append(row)
            output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    if transitions and not all(r["ok"] for r in report["rows"]):
        raise SystemExit("check boundary replay")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--reserved", action="store_true")
    mode.add_argument("--spacing", action="store_true")
    mode.add_argument("--crossing", action="store_true")
    args = parser.parse_args()
    if args.spacing or args.crossing:
        controls(args.output, args.crossing)
    else:
        raise SystemExit(int(not run(args.output, args.reserved, True, layouts, SEED)))

"""Check material station identity and local motion across narrow diagonal webs."""

import argparse
import math
from pathlib import Path
import random

import numpy as np
import torch

from probe_paired_native import run as native
from validate_bicubic_block import roof
from validate_diagonal_bores import pair
from validate_loft_motion import vectors
from validate_mixed_openings import run
from validate_opening_replay import measure, valid
from validate_paired_squares import check

SEED = 516293
CONFIRMATION = 934817
AUDIT = 627841
VERIFICATION = 375219


def layouts(reserved, seed):
    if not reserved:
        for angle in (30, 45, 60):
            yield [8., 2., 2., 2., 2., *pair(.001, angle, (2., .6)), 24., -37.]
        return
    rng = random.Random(seed)
    for i in range(16):
        radii = rng.uniform(1.8, 2.1), rng.uniform(.5, .7)
        gap = math.exp(rng.uniform(math.log(.0002), math.log(.0009)))
        angle = -45 if i % 2 else 45
        stock = [rng.uniform(6, 10), *(rng.uniform(-2, 2) for _ in range(4))]
        pose = [rng.uniform(-55, 55) for _ in range(2)]
        yield [*stock, *pair(gap, angle, radii), *pose]


def stations(x):
    """Ordered Cartesian reference for both caps of both drill walls."""
    t = np.arange(96)/96
    q = (1-t)**2, math.sqrt(2)*t*(1-t), t**2
    a, b = (q[0]+q[1])/sum(q), (q[1]+q[2])/sum(q)
    u, v = np.concatenate((a, -b, -a, b)), np.concatenate((b, a, -b, -a))
    rims = []
    for i in (5, 8):
        cx, cy, r = x[i:i+3]
        px, py = cx+r*u, cy+r*v
        z = roof([12., 10., *x[:5]], px/12., py/10.)[0]
        rims.extend([np.stack([px, py, heights]) for heights in (np.zeros_like(z), z)])
    px, py, pz = np.concatenate(rims, axis=1)
    c, d = np.cos(np.deg2rad(x[-2:]))
    s, w = np.sin(np.deg2rad(x[-2:]))
    py, pz = c*py-s*pz, s*py+c*pz
    return np.column_stack((d*px-w*py, w*px+d*py, pz))


def match(vertices, expected):
    # Resolve once. All later comparisons keep the same indices.
    indices = []
    for block in np.array_split(expected, 16):
        dist = torch.cdist(torch.from_numpy(block), vertices)
        indices.extend(dist.argmin(1).tolist())
    if len(set(indices)) != 1536:
        raise ValueError("merged rim stations")
    return np.array(indices)


def evaluate(row, path):
    metrics = row["replay"] = dict(edits=0, station_mm=0., position_mm=0., normal=0.)
    base = {}

    def inspect(u, count, v, f, n, a, meta):
        v, n = v.detach(), n.detach()
        expected = stations(u.tolist())
        if count not in base:
            base[count] = match(v, expected), f, a, meta
        indices, faces, attrs, source = base[count]
        if not (torch.equal(faces, f) and torch.equal(attrs, a) and meta.signature == source.signature):
            raise ValueError("fresh layout changed")
        station = float(np.abs(v.numpy()[indices]-expected).max())
        if not station < 1e-7:
            raise ValueError(f"fresh rim mismatch {station}")
        metrics["station_mm"] = max(metrics["station_mm"], station)
        if meta is source:
            return
        z = vectors(source.handle.evaluate_frozen_f64_bytes(u.tolist()))
        h = vectors(source.handle.evaluate_frozen_normals_f64_bytes(u.tolist()))
        if not (valid(measure(v, f, n, a)) and valid(measure(z, f, h, a))):
            raise ValueError("invalid fresh or replayed mesh")
        for name, err in (("station_mm", np.abs(z.numpy()[indices]-expected).max()),
                          ("position_mm", (v-z).abs().max()), ("normal", (n-h).abs().max())):
            if not float(err) < 1e-7:
                raise ValueError(f"{name} error {err}")
            metrics[name] = max(metrics[name], float(err))
        metrics["edits"] += 1

    return check(row, path, edit=-.1, inspect=inspect) and metrics["edits"] == 52


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--reserved", action="store_true")
    mode.add_argument("--confirmation", action="store_true")
    mode.add_argument("--audit", action="store_true")
    mode.add_argument("--native", action="store_true")
    mode.add_argument("--native-all", action="store_true")
    mode.add_argument("--native-audit", action="store_true")
    mode.add_argument("--verification", action="store_true")
    mode.add_argument("--native-verification", action="store_true")
    args = parser.parse_args()
    if args.verification:
        raise SystemExit(int(not run(args.output, True, True, layouts, VERIFICATION, evaluate)))
    if args.native_verification:
        raise SystemExit(native(args.output, Path("target/release/examples/inspect_square_pair"),
                                False, True, spacing=False, extra=("confirmation", "audit", "verification")))
    if args.native or args.native_all or args.native_audit:
        raise SystemExit(native(args.output, Path("target/release/examples/inspect_square_pair"),
                                False, True, spacing=False, extra=("confirmation", "audit") if args.native_audit
                                else ("confirmation",) if args.native_all else ()))
    seed = AUDIT if args.audit else CONFIRMATION if args.confirmation else SEED
    reserved = args.reserved or args.confirmation or args.audit
    raise SystemExit(int(not run(args.output, reserved, True, layouts, seed, evaluate)))

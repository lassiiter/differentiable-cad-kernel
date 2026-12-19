"""Independent f32 cap winding check with oblique stock and unequal tools."""

import argparse
import json
from math import cos, radians, sin
from pathlib import Path

import numpy as np

from check_bore_study import require
from probe_joined_reuse import boundary, surface
from validate_drilled_rounds import matrix
from validate_joined_caps import SCOPES, run
from validate_joined_replay import passed, reference


ANGLES = [sign*d for d in (1, 6, 12, 24, 48, 90) for sign in (-1, 1)]


def parameters(turn, reverse):
    theta = radians(24.75+turn)
    dx, dy = .875*cos(theta), .875*sin(theta)
    a, b = [1.04, 6.-dx, 5.-dy], [.81, 6.+dx, 5.+dy]
    if reverse:
        a, b = b, a
    return [12., 10., 8., 1.25, *a, 125., -51., *b]


def cases():
    for i, scope in enumerate(SCOPES):
        for reverse in (False, True):
            yield dict(id=i, scope=scope, x=parameters(0, reverse), shift=[3., -4., 1.],
                       gap=-.1, reverse=reverse, seed=None)


def check(base, current, row):
    orig, ids, caps = base
    xyz, after, fresh = current
    fixed = np.ones(len(orig), dtype=bool)
    fixed[ids] = False
    require(np.array_equal(ids, after) and np.array_equal(orig[fixed], xyz[fixed]), "identity")
    x = row["x"]
    # Inverse placement recovers each cap plane in stock coordinates.
    rotation = matrix([*x[:4], *x[7:9]])
    local = (xyz-row["shift"]) @ rotation
    minimum, delta = float("inf"), 0.
    for old, new in zip(caps, fresh, strict=True):
        require(boundary(old) == boundary(new), "wire mismatch")
        z = local[new, 2]
        sign = 1 if z.mean() > x[2]/2 else -1
        require(np.ptp(z) < 4e-6, "plane")

        def areas(tri):
            a, b, c = local[tri].transpose(1, 0, 2)
            return sign*np.cross(b-a, c-a)[:, 2]/2

        retained, actual = areas(old), areas(new)
        require(actual.min() > 0, "fresh inverted")
        delta = max(delta, abs(retained.sum()-actual.sum()))
        minimum = min(minimum, retained.min())
    return dict(min_mm2=float(minimum), delta_mm2=float(delta),
                changed=any(not np.array_equal(a, b) for a, b in zip(caps, fresh, strict=True)))


def verify(row):
    for n in ("24", "48"):
        raw = row["result"][n]
        if "capture_error" in raw or raw["capture_us"] <= 0:
            return False
        for d, q in zip(ANGLES+[0], raw["edits"], strict=True):
            x = parameters(d, row["reverse"])
            volume = reference(row["scope"], x, row["shift"])["mm3"]
            if q["delta_mm2"] >= 1e-8 or not passed(q, q["min_mm2"] > 0, q["changed"], volume):
                return False
    return True


def probe(row, worker):
    def call(**extra):
        print(json.dumps({**row, "path": "", **extra}), file=worker.stdin, flush=True)
        return json.loads(worker.stdout.readline())

    xs = [parameters(d, row["reverse"]) for d in ANGLES]
    result = call(trials=[[x[4:7], x[9:12]] for x in xs])
    base = call(read_back=True)
    for i, x in enumerate(xs+[row["x"]]):
        current = call(x=x, read_back=True) if i < len(xs) else base
        for n in ("24", "48"):
            q = check(surface(base, n), surface(current, n), row)
            if "edits" in result[n]:
                result[n]["edits"][i].update(q)
    row["result"] = result
    return verify(row)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    raise SystemExit(0 if run(args.binary, args.output, probe, cases) else 1)

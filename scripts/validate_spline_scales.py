"""Check spline geometry under independent rescaling of each knot domain."""

import argparse
from collections import Counter
import json
import math
from pathlib import Path
import random
import subprocess


def cases(reserved):
    if reserved:
        rng = random.Random(426117)
        for _ in range(96):
            a, b = (10**rng.uniform(-40, 40) for _ in range(2))
            u, v = rng.random(), rng.random()
            height = rng.uniform(-2., 2.)
            for w in (1., 10**rng.uniform(-.6, .6)):
                yield a, b, u, v, w, height
        return
    for a, b in [(1., 1.), (1e9, 1e9), (1e18, 1.), (1e-30, 1.),
                 (1., 1e-35), (1e-40, 1e-40), (1e40, 1e-40)]:
        for u, v in [(0., 0.), (.25, .75), (1., 1.)]:
            for w in (1., 2.):
                yield a, b, u, v, w, .5


def reference(u, v, w, h):
    # Weighting the second column gives a fractional linear change of u.
    d = 1+(w-1)*u
    y = w*u/d
    dy = w/d**2
    ddy = -2*w*(w-1)/d**3
    p = [h*y*v, y, v]
    n = [1., -h*v, -h*y]
    length = math.hypot(*n)
    return dict(position=p, partial_position=p, normal=[x/length for x in n],
                du=[h*v*dy, dy, 0.], dv=[h*y, 0., 1.], duu=[h*v*ddy, ddy, 0.],
                duv=[h*dy, 0., 0.], dvv=[0., 0., 0.])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--reserved", action="store_true")
    args = parser.parse_args()
    inputs = list(cases(args.reserved))
    command = ["cargo", "run", "--quiet", "--release", "--locked", "-p",
               "vcad-kernel-nurbs", "--example", "parameter_scales"]
    batch = "".join(" ".join(map(str, case))+"\n" for case in inputs)
    lines = subprocess.check_output(command, text=True, input=batch).splitlines()
    rows = []
    for x, line in zip(inputs, lines, strict=True):
        values = list(map(float, line.split()))
        assert len(values) == 24
        errors = {}
        for i, (key, ref) in enumerate(reference(*x[2:]).items()):
            delta = math.dist(values[3*i:3*i+3], ref)
            errors[key] = delta if math.isfinite(delta) else None
        failed = [k for k, v in errors.items() if v is None or v >= 1e-10]
        rows.append(dict(x=x, errors=errors, failed=failed))
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  rustc=subprocess.check_output(["rustc", "--version"], text=True).strip(),
                  reserved=args.reserved, rows=rows)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(Counter(k for row in rows for k in row["failed"]))
    print(sum(not row["failed"] for row in rows), "/", len(rows))
    return all(not row["failed"] for row in rows)


if __name__ == "__main__":
    raise SystemExit(int(not main()))

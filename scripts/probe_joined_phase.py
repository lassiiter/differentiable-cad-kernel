"""Drive the stock-relative strip direction across half-grid angles."""

import argparse
from functools import partial
import math
from pathlib import Path

from validate_joined_caps import probe, run, SCOPES


def cases():
    angles = [0.] + [k*180./96+offset for k in (1, 15) for offset in (-.001, 0., .001)]
    for i, degrees in enumerate(angles):
        theta = math.radians(degrees)
        u, v = .95*math.cos(theta), .95*math.sin(theta)
        for j, scope in enumerate(SCOPES):
            for reverse in (False, True):
                s = -1 if reverse else 1
                x = [12., 10., 8., 1.25, 1., 6.-s*u, 5.-s*v, 0., 0., 1., 6.+s*u, 5.+s*v]
                yield dict(id=4*i+j, scope=scope, x=x, shift=[0.]*3, gap=-.1,
                           angle=degrees, reverse=reverse, seed=None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    ok = run(args.binary, args.output, partial(probe, check_mesh=True), cases)
    raise SystemExit(0 if ok else 1)

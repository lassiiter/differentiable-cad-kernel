"""Run the published cap controls or a separate layout-only confirmation."""

import argparse
from functools import partial
import math
from pathlib import Path
import random

from validate_bore_web import SCOPES
from validate_joined_bores import programs, run as geometry
from validate_joined_fresh import probe
from validate_joined_motion import run, probe as motion


SEED = 619783


def confirmation():
    draw = random.Random(SEED).uniform
    for i in range(32):
        a, b = draw(.7, 1.1), draw(.7, 1.1)
        gap = -10**draw(-5., -.5)
        angle = math.radians(draw(0., 360.))
        d = (a+b+gap)/2
        dx, dy = d*math.cos(angle), d*math.sin(angle)
        x = [12., 10., 8., 1.25, a, 6.-dx, 5.-dy, draw(-45., 45.), draw(-45., 45.), b, 6.+dx, 5.+dy]
        shift = [draw(-5., 5.) for _ in range(3)]
        for reverse in (False, True):
            y = x.copy()
            if reverse:
                y[4:7], y[9:12] = y[9:12], y[4:7]
            yield dict(id=i, scope=SCOPES[i % 4], x=y, shift=shift, gap=gap, seed=SEED, reverse=reverse)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--mode", choices=("static", "fresh", "motion"), required=True)
    parser.add_argument("--confirm", action="store_true")
    args = parser.parse_args()
    source = confirmation if args.confirm else programs
    if args.mode == "static":
        ok = geometry(args.binary, args.output, True, source)
    else:
        evaluate = partial(probe, check_mesh=True) if args.mode == "fresh" else motion
        ok = run(args.binary, args.output, evaluate, source)
    raise SystemExit(0 if ok else 1)

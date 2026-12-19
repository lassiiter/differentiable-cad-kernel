"""Scaled near-contact derivatives and separate probes around sampling events."""

import argparse
from itertools import product
import json
import math
from pathlib import Path
import random

from probe_cross_drill_motion import header, probe
from probe_cross_wall import hits


def cases(neighbors):
    if not neighbors:
        for k, direction, side in product((.25, .5, 2., 4.), (1, -1), (1, -1)):
            yield dict(scale=k, direction=direction, side=side, azimuth=0., spin=0., gap=.0001)
    else:
        # Independent of the regression angles. Include edits straddling
        # dyadic clearance thresholds, where an envelope can change.
        draw = random.Random(674210).uniform
        for i in range(24):
            gap = 5.*2.**(-16+i//4) if i < 12 else 10.**draw(-4.2, -2.)
            yield dict(scale=1., direction=(-1)**i, side=(-1)**(i//2),
                       azimuth=draw(-180., 180.), spin=draw(-40., 40.), gap=gap)


def transitions():
    # The nominal stock has 158 cap chords before local refinement.
    # Center edits on the diagonal guide's half-level transition.
    for depth in range(2, 6):
        pitch = math.tau/(158*2**depth)
        gap = 5.*(1.-math.cos(6.*pitch))
        for angle in (0., 180./158., 17.):
            yield dict(scale=1., direction=1, side=1, azimuth=angle, spin=0., gap=gap)


def run(conf):
    k, side, angle = conf["scale"], conf["side"], conf["azimuth"]
    row = dict(**conf, radius=1.5, offset=side*(3.5-conf["gap"]), segments=48, ok=False)
    try:
        probe(row, convergence=True, section=lambda v, f: hits(v/k, f, side, angle))
    except Exception as exc:
        row["error"] = repr(exc)[:300]
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--neighbors", action="store_true")
    group.add_argument("--transitions", action="store_true")
    args = parser.parse_args()
    result = dict(**header(), rows=[])
    inputs = transitions() if args.transitions else cases(args.neighbors)
    for i, conf in enumerate(inputs):
        row = run(conf)
        result["rows"].append(row)
        tmp = args.output.with_suffix(".tmp")
        tmp.write_text(json.dumps(result, allow_nan=False, separators=(",", ":"))+"\n")
        tmp.replace(args.output)
        print(i, row.get("error", ""), row.get("slope_error"),
              sum(e.get("layout", False) and "error" not in e
                  for q in row.get("probes", []) for e in q["ends"]), flush=True)

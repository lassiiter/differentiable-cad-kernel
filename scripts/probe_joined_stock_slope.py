"""Check fully rounded stock radius slopes independently of any slot assignment."""

import argparse
from functools import partial
from pathlib import Path

from validate_joined_stock import RES, cohort, mixed, read, reference, run

STEPS = (.025, .0125)


def extrapolate(values, field):
    slopes = [(ends[1][field]-ends[0][field])/(2*h)
              for ends, h in zip(values, STEPS, strict=True)]
    return (4*slopes[1]-slopes[0])/3


def probe(row, worker):
    ok = True
    for state, x in (("base", row["x"]), ("mixed", mixed(row))):
        trials = []
        for h in STEPS:
            pair = []
            for sign in (-1, 1):
                y = x.copy()
                y[3] += sign*h
                result = read(row, y, worker)
                end = dict(radius=y[3], exact=reference("all", y, row["shift"])["mm3"])
                for n in RES:
                    m = result[n]
                    ok &= m["open"] == m["overused"] == 0
                    end[n] = m["mass"]
                pair.append(end)
            trials.append(pair)
        row[state] = trials
    return ok


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    ok = run(args.binary, args.output, probe, partial(cohort, "all"))
    raise SystemExit(0 if ok else 1)

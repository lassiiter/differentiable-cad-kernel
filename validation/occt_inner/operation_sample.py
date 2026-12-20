"""Vary each example's existing scalar while retaining every operation survey gate."""

import argparse
import json
from pathlib import Path
import random
import subprocess

from operations import (LABELS, LIMITS, SCRATCH, SEGMENTS, START, STEPS, UNITS,
                        attempt, environment, run, serialize)

SEED = 807024
FROZEN = [1e-5, 5e-6]


def inputs():
    draw = random.Random(SEED).uniform
    for name, value in sorted(START.items()):
        for band, bounds in (("lower", (.81, .93)), ("upper", (1.08, 1.20))):
            yield name, band, value*draw(*bounds)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    SCRATCH.mkdir(exist_ok=True, parents=True)
    data = dict(environment=environment(), seed=SEED, segments=SEGMENTS, steps=STEPS,
                frozen_steps=FROZEN, limits=LIMITS, observables=LABELS, units=UNITS,
                revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                rows=[])
    for kind, band, x in inputs():
        result = attempt(lambda: run(kind, x, FROZEN))
        data["rows"].append(dict(kind=kind, band=band, value=x, result=result))
        print(kind, band, result["ok"], [k for k, v in result.items() if isinstance(v, dict)
                                        and not v["ok"]], result.get("exception", ""), flush=True)
        args.output.write_text(json.dumps(data, default=serialize, allow_nan=False)+"\n")
    print(sum(r["result"]["ok"] for r in data["rows"]), "of", len(data["rows"]))

"""Independent four-hole histories with arbitrary spin and insertion order."""

import argparse
import json
from pathlib import Path
import random
import tempfile

import cadquery as cq

from probe_four_drill_motion import header, run
from probe_separated_drills import compare

SEED = 752164


def cases():
    u = random.Random(SEED).uniform
    for j in range(4):
        order = [1, 2, 0, 3] if j % 2 else [3, 0, 2, 1]
        angle = 0. if j < 2 else u(24., 56.)
        blind = [bool(j % 2 and i % 2) for i in range(4)]
        tools, spins = [], []
        for i in range(4):
            r = u(.84, 1.28)
            y = u(-.36, .36)
            z = 2.+4*i+u(-.18, .18)
            end = u(-.9, .9)
            tools.append([r, y, z, end if blind[i] else 7., i*angle])
            spins.append(u(8., 72.))
        yield dict(tools=tools, order=order, blind=blind, spins=spins, angle=angle)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--segments", type=int, choices=(24, 48), required=True)
    args = parser.parse_args()
    data = dict(**header(), seed=SEED, cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as folder:
        for j, spec in enumerate(cases()):
            row = dict(**spec, id=j, segments=args.segments, ok=False)
            compare(row, Path(folder)/"part.step", inspect_trims=True)
            try:
                run(row, spec)
            except Exception as exc:
                row["error"] = repr(exc)[:300]
            data["rows"].append(row)
            print(j, args.segments, row["ok"], sum(q["ok"] for q in row.get("probes", [])),
                  row.get("error", ""), flush=True)
            args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")

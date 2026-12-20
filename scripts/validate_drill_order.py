"""Check trim sharing on every prefix permutation and near a cutter seam."""

import argparse
import json
import math
from pathlib import Path
import random
import tempfile

import cadquery as cq

from probe_separated_drills import compare, features, header, histories

SEED = 741253


def seam(r, gap):
    # Fourth regular angular sample plus signed cutter arc distance in mm.
    n = max(64, math.ceil(math.pi/math.acos(1.-.001/r)))
    count = 4*((n+3)//4)
    return 4.*360./count+math.degrees(gap/r)


def cohort(mode):
    if mode == "orders":
        yield from histories()
    elif mode == "sweep":
        base = list(histories())
        for j in (80, 104):
            for distance in (0., .00001, .0001, .0005, .001, .0014, .0016, .002, .005):
                for gap in ((distance, -distance) if distance else (0.,)):
                    yield dict(**base[j], gap=gap, spins=[19.]*3+[seam(1.125, gap)])
    elif mode == "draw":
        u = random.Random(SEED).uniform
        base = list(histories())
        for j in range(12):
            spec = base[80 if j % 2 == 0 else 104]
            tools = [[r*u(.95, 1.05), y+u(-.06, .06), z+u(-.2, .2), end, a+u(-1., 1.)]
                     for i, r, y, z, end, a in features(spec)]
            gap = (-1)**(j//2)*u(.00005, .00135)
            spins = [u(5., 75.) for _ in range(3)]+[seam(tools[3][0], gap)]
            for order in ([0, 1, 2, 3], [2, 0, 1, 3]):
                yield dict(order=order, tools=tools, spins=spins, gap=gap, blind=spec["blind"])
    else:
        raise ValueError(mode)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--mode", choices=("orders", "sweep", "draw"), default="orders")
    parser.add_argument("--segments", type=int, choices=(24, 48), default=48)
    parser.add_argument("--height-rows", type=int, default=1)
    args = parser.parse_args()
    data = dict(**header(), mode=args.mode, segments=args.segments, cadquery=cq.__version__,
                seed=SEED if args.mode == "draw" else None, rows=[])
    with tempfile.TemporaryDirectory() as folder:
        for j, spec in enumerate(cohort(args.mode)):
            row = dict(**spec, segments=args.segments)
            if args.height_rows != 1:
                row["height_rows"] = args.height_rows
            compare(row, Path(folder)/"part.step", inspect_trims=True)
            data["rows"].append(row)
            print(j, row["occt"]["ok"], row["direct"].get("shared"), row["capture"].get("shared"),
                  row["capture"].get("step", {}).get("ok"), row["capture"].get("closed_oriented"),
                  flush=True)
            args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")

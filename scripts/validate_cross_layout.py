"""Perturb a drill extremum across a chosen cap vertex in the stock frame."""

import argparse
import json
import math
from pathlib import Path
import tempfile

from probe_cross_drill import header
from probe_cross_drill_motion import probe
from validate_cross_drill import run


def cases():
    # At R=5 the sag grid has 158 stations. Align the low or high end
    # of the opening with one of them, then cross it by editing radius.
    count = math.ceil(math.pi/math.acos(1-.001/5))
    for index, azimuth in ((0, 0.), (3, 0.), (-4, 0.), (9, 17.), (-11, -22.), (19, 37.)):
        for side in (-1, 1):
            y = 5*math.sin(math.tau*index/count-math.radians(azimuth))-side*1.5
            for sign in (1, -1):
                yield dict(station=index, azimuth=azimuth, side=side, offset=y, direction=sign,
                           spin=0. if index == 0 else 19., radius=1.5)


def trial(conf, path):
    item = dict(**conf, edits=[], motions=[])
    for n in (24, 48):
        motion = dict(**conf, segments=n, ok=False)
        try:
            probe(motion)
        except Exception as exc:
            motion["error"] = repr(exc)[:300]
        item["motions"].append(motion)
    for delta in (0., -5e-6, -1e-6, 1e-6, 5e-6):
        row = run(path, conf["offset"], conf["direction"], conf["spin"],
                  conf["radius"]+delta, conf["azimuth"])
        item["edits"].append(row)
    return item


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    if args.output.exists():
        prev = json.loads(args.output.read_bytes())
        if any(prev[k] != data[k] for k in data if k != "rows"):
            raise ValueError("changed code or environment")
        data = prev
    with tempfile.TemporaryDirectory() as folder:
        for i, config in enumerate(cases()):
            if i < len(data["rows"]):
                if not config.items() <= data["rows"][i].items():
                    raise ValueError("changed case")
                continue
            item = trial(config, Path(folder)/"part.step")
            data["rows"].append(item)
            print(i, sum(m["ok"] for m in item["motions"]),
                  sum(bool(e["direct"].get("ok")) for e in item["edits"]), flush=True)
            tmp = args.output.with_suffix(".tmp")
            tmp.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
            tmp.replace(args.output)

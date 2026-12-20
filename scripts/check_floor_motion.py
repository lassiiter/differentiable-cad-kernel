"""Recompute clearance, replay, geometry and motion gates from recorded measurements."""

import argparse
from collections import Counter
import gzip
from itertools import product
import json
import math
from pathlib import Path

from check_blind_drill import solid
from check_blind_motion import motion, slopes
from check_bore_study import require
from probe_blind_drill import analytical, valid
from probe_blind_limits import cases
from probe_floor_slopes import inputs
from validate_blind_motion import target
from validate_floor_motion import SEED, cohort
from validate_oblique_motion import integral

REFUSAL = "uncertified surface-surface intersection"


def boundaries(old, current, replay):
    counts = Counter()
    moves = iter(replay)
    for spec, base, row in zip(cases(), old, current, strict=True):
        require(spec.items() <= base.items() and spec.items() <= row.items(), spec)
        require(row["occt"] == base["occt"], spec)
        gap = spec["margin"]
        if gap <= 0.:
            move = next(moves)
            require(spec.items() <= move.items() and move["start"] == spec["end"]*(spec["limit"]-.001), spec)
            for path in ("position", "normal"):
                result = move[path]
                require(result["kind"] == "CadBuildError" and REFUSAL in result["refusal"]
                        and "size" not in result, spec)
            for path in ("direct", "capture"):
                require(set(row[path]) == {"refusal"} and REFUSAL in row[path]["refusal"], spec)
            counts["contact" if gap == 0. else "partial"] += 1
            if gap == 0. and not spec["tilt"]:
                for path in ("direct", "capture"):
                    result = base[path]
                    require(result["shared"] == (spec["end"] > 0), spec)
                    require(result["step"]["ok"] == (spec["end"] > 0 or spec["y"] != 0.), spec)
                if not base["direct"]["step"]["ok"]:
                    require(base["direct"]["step"]["max_mm"] > 1e-4, spec)
                    counts["old off support"] += 1
            if gap < 0. and "mesh" in base["capture"]:
                require(base["capture"]["closed_oriented"] and "refusal" in base["capture"], spec)
                counts["old partial mesh"] += 1
            continue
        full = integral(5., 1.5, spec["y"], spec["tilt"])
        ref = (400*math.pi+full["volume"])/2-2.25*math.pi*spec["floor"]
        solid(row["occt"], ref, spec)
        recovered = spec["tilt"] != 0. and gap < .5
        counts["recovered" if recovered else "retained"] += 1
        for version in (base, row):
            for route in ("capture", "direct"):
                result = version[route]
                if version is base and recovered:
                    require(REFUSAL in result["refusal"], spec)
                    continue
                solid(result["step"], ref, spec)
                require(result["shared"], spec)
                if route == "capture":
                    require(result["closed_oriented"] and valid(result["mesh"]) and analytical(result["seeding"]), spec)
                    require(abs(result["mesh"]["signed_mm3"]/ref-1.) < .01, spec)
    require(next(moves, None) is None, "extra replay")
    require(counts == {"recovered": 32, "retained": 40, "partial": 24, "contact": 24,
                       "old off support": 2, "old partial mesh": 2}, counts)
    print(dict(counts))


def rates(rows, first):
    failures, errors = [], []
    for ((i, (x, sign)), rev), row in zip(product(enumerate(inputs()), (False, True)), rows, strict=True):
        label = (i, rev)
        require((i, x, sign, rev) == tuple(row[k] for k in ("id", "x", "sign", "reverse")), label)
        require(valid(row["mesh"]) and analytical(row["seeding"]), label)
        ref = target(x)
        require(ref == row["target"], label)
        err = abs(row["rates"]["radius"]/ref["radius"]-1.)
        errors.append(err)
        if first and err >= .01:
            failures.append(label)
            require(not row["ok"], label)
        else:
            slopes(row, ref, label)
            require(row["ok"], label)
    require(failures == (list(product((1, 2, 7, 8), (False, True))) if first else []), failures)
    print("initial" if first else "current", len(rows), "radius max", max(errors), "failed", len(failures))


def check(folder, static=False):
    def read(key):
        path = folder/f"{key}.json"
        return json.loads(path.read_bytes() if path.exists() else gzip.decompress(path.with_suffix(".json.gz").read_bytes()))

    current, first, old = map(read, ("limits", "initial-limits", "depth-old"))
    require(len({record["extension"] for record in (current, first, old)}) == 3, "distinct builds")

    def matched(name, expected=current):
        data = read(name)
        require(all(data[k] == expected[k] for k in ("extension", "revision")), name)
        return data

    for data, name, initial in ((first, "initial-slopes", True), (current, "slopes", False)):
        boundaries(old["rows"], data["rows"], matched("replay")["rows"])
        rates(matched(name, data)["rows"], initial)
    if not static:
        for reserved, reverse in product((False, True), repeat=2):
            key = ("near" if reserved else "depth")+("-reverse" if reverse else "")
            motion(matched(key), reverse, reserved, cohort, SEED)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--static", action="store_true")
    args = parser.parse_args()
    check(args.folder, args.static)

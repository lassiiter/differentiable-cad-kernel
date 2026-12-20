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
from probe_floor_sampling import SEED as SIZE_SEED, sizes, switches, varied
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


def size_rows(data, *, trial=False, original=False):
    failures, open_mesh, errors = [], [], []
    specs = list(sizes())
    if not trial:
        require(data["seed"] == SIZE_SEED, "size seed")
        specs.extend(varied())
    for i, (x, row) in enumerate(zip(specs, data["sizes"], strict=True)):
        require((x, 1, False) == tuple(row[k] for k in ("x", "sign", "reverse")), i)
        ref = target(x)
        require(row["target"] == ref and analytical(row["seeding"]), i)
        require(row["valid"] == valid(row["mesh"]), i)
        if not row["valid"]:
            open_mesh.append(i)
            require(not row["mesh"]["closed"] and not row["ok"], i)
            continue
        err = abs(row["rates"]["radius"]/ref["radius"]-1.)
        errors.append(err)
        if err >= .01:
            failures.append(i)
            require(not row["ok"], i)
        else:
            require(row["ok"], i)
            slopes(row, ref, i)
    require(open_mesh == ([6, 7] if trial else []), open_mesh)
    if not (trial or original):
        require(failures == [0, 26, 32, 34, 48, 60, 68, 83, 90], failures)
    print("size inputs", len(specs), "open", len(open_mesh), "slope misses", len(failures), "max closed", max(errors))


def sampling(data, *, trial=False, original=False):
    size_rows(data, trial=trial, original=original)
    jumps = []
    for spec, row in zip(switches(), data["switches"], strict=True):
        require(spec == tuple(row[k] for k in ("x", "sign", "reverse")), spec)
        require(row["signature"] == row["layout"] == original, spec)
        for side, end, replay in zip((-1, 1), row["ends"], row["replay"], strict=True):
            require(side == end["side"] and valid(end["mesh"]) and end["valid"], spec)
            require(abs(end["floor_rate"]/(-math.pi*2.25)-1.) < .01, spec)
            for key in ("positions", "normals"):
                if original:
                    require(replay["valid"] and replay[key]["size"] > 0, spec)
                else:
                    require(replay[key]["kind"] == "TopologyChangedError" and "size" not in replay[key], spec)
        a, b = row["ends"]
        require((a["vertices"] == b["vertices"]) == original, spec)
        jumps.append(abs(a["mesh"]["signed_mm3"]-b["mesh"]["signed_mm3"]))
    print("threshold pairs", len(jumps), "same layout", original, "largest volume change", max(jumps))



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

    trial = read("rim-limits")
    require(trial["extension"] not in {first["extension"], old["extension"], current["extension"]}, "rim build")
    for data, name, initial in ((first, "initial-slopes", True), (trial, "rim-slopes", False),
                                (current, "slopes", False)):
        replay = matched("rim-replay", trial) if data is trial else matched("replay")
        boundaries(old["rows"], data["rows"], replay["rows"])
        rates(matched(name, data)["rows"], initial)
    before, after = read("grid-first"), matched("switch")
    require(before["extension"] == first["extension"], "initial sampler")
    sampling(before, original=True)
    sampling(matched("rim-switch", trial), trial=True)
    sampling(after)
    for a, b in zip(before["sizes"], after["sizes"], strict=True):
        require(not a["ok"] or b["ok"], a["x"])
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

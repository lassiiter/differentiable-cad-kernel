"""Audit shallow stock volume flux, mesh switches, STEP supports and motion."""

import argparse
from collections import Counter
import gzip
from itertools import product
import json
import math
from pathlib import Path

from check_blind_motion import export, motion, slopes
from check_bore_study import require
from check_floor_motion import boundaries, rates, sampling
from probe_blind_drill import analytical, valid
from probe_floor_sampling import SEED as SIZE_SEED, sizes, varied
from probe_shallow_alignment import boundaries as pairs, configurations
from validate_blind_motion import target
from validate_floor_motion import SEED as FLOOR_SEED, cohort as floors
from validate_shallow_motion import MISSES, SEED, cohort


def contributions(data, flux, previous):
    require(data["seed"] == SIZE_SEED, "size seed")
    failed, errors, stock, cutter = [], [], [], []
    for i, (x, row, ref) in enumerate(zip((*sizes(), *varied()), data["sizes"], flux["rows"], strict=True)):
        require(x == row["x"] == ref["x"] and row["sign"] == 1 and not row["reverse"], i)
        require(row["mesh"] == ref["mesh"] and valid(ref["mesh"]) and analytical(row["seeding"]), i)
        require(ref["target"] == target(x)["radius"] and ref["rate"] == row["rates"]["radius"], i)
        p = ref["parts"]
        require(set(p) == {"caps", "stock", "floor", "cutter"}, i)
        require(abs(sum(p.values())-ref["rate"]) < 1e-9 and max(abs(p[k]) for k in ("caps", "floor")) < 1e-9, i)
        errors.append(abs(ref["rate"]/ref["target"]-1.))
        stock.append(abs(p["stock"]/ref["target"]))
        cutter.append(abs(p["cutter"]/ref["target"]-1.))
        if errors[-1] >= .01:
            failed.append(i)
            require(not row["ok"], i)
        else:
            require(row["ok"], i)
            slopes(row, target(x), i)
    require(failed == (list(MISSES) if previous else []), failed)
    print("before" if previous else "after", len(errors), "misses", len(failed),
          "peak relative errors", max(errors), max(stock), max(cutter))


def alignment_rows(data, previous):
    failures = Counter()
    refs = product(configurations(), (1, -1), (False, True))
    for ((kind, i, x), sign, reverse), row in zip(refs, data["rows"], strict=True):
        spec = kind, i, x, sign, reverse
        require(spec == tuple(row[k] for k in ("kind", "id", "x", "sign", "reverse")), spec)
        if "error" in row:
            require(previous and "VolumeDisagreement" in row["error"] and "mesh" not in row, spec)
            failures[kind] += 1
            continue
        ref = target(x)
        require(row["valid"] and valid(row["mesh"]) and row["target"] == ref, spec)
        require(abs(row["mesh"]["signed_mm3"]/ref["volume"]-1.) < .01, spec)
        error = abs(row["radius"]/ref["radius"]-1.)
        require(error == row["slope_error"] and (previous or error < .01), spec)
        export(row["step"], x, sign, spec)
    require(failures == ({"mixed": 14, "angle": 9} if previous else {}), failures)
    print("alignment", len(data["rows"]), "refusals", dict(failures))


def alignment(data, previous):
    alignment_rows(data, previous)
    jumps = {2: [], 8: []}
    for spec, row in zip(pairs(), data["boundaries"], strict=True):
        require(spec.items() <= row.items(), spec)
        require(not row["signature"] and not row["layout"], spec)
        for side, end, replay in zip((-1, 1), row["ends"], row["replay"], strict=True):
            require(end["side"] == side and end["valid"] and valid(end["mesh"]), spec)
            require(abs(end["floor_rate"]/(-math.pi*2.25)-1.) < .01, spec)
            x = spec["x"].copy()
            x[spec["parameter"]] += side*spec["h"]
            require(abs(end["mesh"]["signed_mm3"]/target(x)["volume"]-1.) < .01, spec)
            for route in ("positions", "normals"):
                require(replay[route]["kind"] == "TopologyChangedError" and "size" not in replay[route], spec)
        a, b = row["ends"]
        require(a["vertices"] != b["vertices"], spec)
        jumps[spec["parameter"]].append(abs(a["mesh"]["signed_mm3"]-b["mesh"]["signed_mm3"]))
    for param, values in jumps.items():
        print("axis", param, len(values), "switches, max volume change", max(values))


def check(folder, development=False):
    def read(key):
        p = folder/f"{key}.json"
        return json.loads(p.read_bytes() if p.exists() else gzip.decompress(p.with_suffix(".json.gz").read_bytes()))

    grid, old = read("grid"), read("old-grid")
    require(grid["extension"] != old["extension"], "native builds")

    def matched(key, previous=False):
        d = read(key)
        require(d["extension"] == (old if previous else grid)["extension"], key)
        require(previous or d["revision"] == grid["revision"], key)
        return d

    sampling(old)
    for previous, prefix in ((True, "old-"), (False, "")):
        contributions(old if previous else grid, matched(prefix+"flux", previous), previous)
        alignment(matched(prefix+"alignment", previous), previous)
    for reverse in (False, True):
        data = matched("nine"+("-reverse" if reverse else ""))
        motion(data, reverse, False, cohort, SEED)
        for row in data["rows"]:
            require(row["rings"]["strip"]["count"] > 0, row["id"])
    if development:
        return
    for reserved, name, source, seed in ((True, "draw-new", cohort, SEED),
                                           (False, "depth", floors, FLOOR_SEED),
                                           (True, "near", floors, FLOOR_SEED)):
        for reverse in (False, True):
            data = matched(name+("-reverse" if reverse else ""))
            motion(data, reverse, reserved, source, seed)
    boundaries(read("depth-old")["rows"], matched("limits")["rows"], matched("replay")["rows"])
    rates(matched("slopes")["rows"], False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--development", action="store_true")
    args = parser.parse_args()
    check(args.folder, args.development)

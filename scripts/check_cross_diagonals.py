"""Audit the diagonal study, including spin away from the moving seam."""

import argparse
from collections import Counter
import gzip
import json
import math
from pathlib import Path

from check_bore_study import require
from check_cross_correspondence import check
from check_cross_drill import smooth_volume
from probe_cross_drill_motion import slope, valid, analytical
from probe_drill_tilt_limit import angles
from probe_oblique_drill import cases as oblique
from screen_cross_clearance import cases as placements, evaluate
from validate_cross_motion import cases

SEED = 821056


def inspect(folder):
    def load(key):
        p = folder/f"{key}.json"
        return json.loads(p.read_bytes() if p.exists() else gzip.decompress(p.with_suffix(".json.gz").read_bytes()))

    check(folder, diagonals=True)
    ref = load("transitions")
    spin = load("spin")
    independent = load("independent")
    inclined = load("oblique")
    tilt = load("tilt")
    for group in (spin, independent, inclined, tilt):
        require(all(group[k] == ref[k] for k in ("revision", "extension")), "candidate provenance")

    errors = Counter()
    for conf, row in zip(oblique(), inclined["rows"], strict=True):
        require(conf.items() <= row.items(), conf)
        y = conf["offset"]
        c = math.cos(math.radians(conf["tilt"]))
        expected = 400*math.pi - (400*math.pi-smooth_volume(y, 1.5))/c
        require(abs(expected-row["expected"]) < 1e-9 and row["slope"] == slope(y, 1.5)/c, conf)
        reference = row["occt"]
        require(reference["ok"] and reference["valid"] and reference["max_mm"] < 1e-6
                and abs(reference["volume"]/expected-1.) < 1e-8, conf)
        for label in ("step", "24", "48"):
            q = row[label]
            if "error" in q:
                require(conf["tilt"] != 0 and "uncertified surface-surface intersection" in q["error"], conf)
                errors[label] += 1
            elif label == "step":
                require(q["ok"] and q["valid"] and q["shared"] and q["max_mm"] < 1e-6
                        and abs(q["volume"]/expected-1.) < 1e-8, conf)
            else:
                require(valid(q["mesh"]) and analytical(q["seeding"]), conf)
                require(abs(q["mesh"]["signed_mm3"]/expected-1.) < .01
                        and abs(q["rate"]/row["slope"]-1.) < .01, conf)
    print("inclined drill refusals", dict(errors))

    # Count the support misses separately even when export refuses
    # to certify a sub-tolerance tilt. Keep the zero-angle control.
    outcomes = Counter()
    for angle, row in zip(angles(), tilt["rows"], strict=True):
        require(row["radians"] == angle, row)
        if "error" in row:
            require(angle != 0 and "uncertified surface-surface intersection" in row["error"], row)
            outcomes["refused"] += 1
            continue
        require(row["oriented"] and row["positive"] == row["negative"] == 88, row)
        ok = max(row["stock_mm"], row["drill_mm"]) < 1e-8
        outcomes["on supports" if ok else "off support"] += 1
        written = "direct_bytes" in row
        require(written == ("retained_bytes" in row), row)
        if written:
            require(ok and row["direct_bytes"] == row["retained_bytes"] > 0, row)
            outcomes["both exports"] += 1
        else:
            require(angle != 0 and all("cannot verify transverse cylinder trim" in row[key]
                                       for key in ("direct_error", "retained_error")), row)
    print("near-perpendicular diagnostics", dict(outcomes))

    inputs = ((x, sign, n) for reserved in (False, True)
              for x, sign in cases(reserved) for n in (24, 48))
    for (x, sign, n), row in zip(inputs, spin["rows"], strict=True):
        require((row["x"], row["sign"], row["segments"]) == (x, sign, n), row)
        require(row["moving"] == row["moving_seams"] == row["reference"]["seams"] == 2, row)
        require(row["other_speed"] < 1e-9 and row["reference"]["error"] < 1e-6, row)
    print("spin cases with only the two seam nodes moving", len(spin["rows"]))

    require(independent["seed"] == SEED, SEED)
    outcomes = Counter()
    for conf, row in zip(placements(SEED), independent["rows"], strict=True):
        require(conf.items() <= row.items(), conf)
        require(row["target"] == slope(conf["side"]*(3.5-conf["gap"]), 1.5), conf)
        require(row["outcome"] == evaluate(row), conf)
        outcomes[row["outcome"]] += 1
    print("additional placements", dict(outcomes))
    require(outcomes["pass"] == 128, outcomes)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    inspect(parser.parse_args().folder)

"""Audit both releases on the depth-limit diagnostics, including contact failures."""

import argparse
from collections import Counter
import gzip
import json
import math
from pathlib import Path

from check_blind_drill import solid
from check_bore_study import require
from probe_blind_limits import cases
from probe_cross_drill_motion import valid
from validate_oblique_motion import integral


def check(folder):
    def load(key):
        path = folder/f"{key}.json"
        return json.loads(path.read_bytes() if path.exists() else gzip.decompress(path.with_suffix(".json.gz").read_bytes()))

    old, new = load("old-limits"), load("limits")
    require(old["extension"] != new["extension"], "distinct builds")
    counters = [Counter(), Counter()]
    for spec, a, b in zip(cases(), old["rows"], new["rows"], strict=True):
        margin, tilt, end = spec["margin"], spec["tilt"], spec["end"]
        volume = (400*math.pi+integral(5., 1.5, spec["y"], tilt)["volume"])/2-2.25*math.pi*spec["floor"]
        require(a["occt"] == b["occt"], spec)
        if margin <= 0.:
            require(a == b, spec)
        if margin > 0.:
            solid(a["occt"], volume, spec)
        elif margin < 0.:
            require(a["occt"]["valid"] and a["occt"]["volume_rel"] > 1e-8, spec)
        for previous, row, count in ((True, a, counters[0]), (False, b, counters[1])):
            require(spec.items() <= row.items() and abs(row["extrapolated"]-volume) < 1e-10, spec)
            for route in ("direct", "capture"):
                result = row[route]
                if tilt and (previous or margin < .5):
                    require("uncertified surface-surface intersection" in result["refusal"], spec)
                    outcome = "inclined refusal"
                elif margin < 0.:
                    require("refusal" in result and "step" not in result, spec)
                    outcome = "clipped refusal"
                else:
                    if route == "capture":
                        require(result["closed_oriented"] and valid(result["mesh"]), spec)
                        require(abs(result["mesh"]["signed_mm3"]/volume-1.) < .01, spec)
                    step = result["step"]
                    if margin == 0.:
                        require(result["shared"] == (end > 0), spec)
                        require(step["ok"] == (end > 0 or spec["y"] != 0.), spec)
                        outcome = "perpendicular contact"
                    elif previous and margin == .001 and end < 0:
                        require(not step["ok"] and step["max_mm"] > 1e-4, spec)
                        outcome = "support miss"
                    else:
                        solid(step, volume, spec)
                        require(result["shared"], spec)
                        outcome = "verified"
                if route == "capture":
                    count["positive" if margin > 0 else "contact" if margin == 0 else "clipped", outcome] += 1
    for name, count in zip(("previous", "candidate"), counters):
        print(name, dict(count))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)

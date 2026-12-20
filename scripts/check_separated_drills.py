"""Check the separate-bore history baseline, keeping every parallel refusal."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path

from check_bore_study import require
from probe_separated_drills import analytical, cases, reference, valid


def check(data, *, paired_fix=False):
    outcomes, errors = Counter(), []
    for spec, row in zip(cases(), data["rows"], strict=True):
        ref = reference(spec)
        require(spec.items() <= row.items() and row["target"] == ref, spec)
        planes = 2+sum(spec["blind"])
        paired = len(spec["order"]) == 2
        refused = paired and spec["angle"] == 0. and not paired_fix

        def solid(step):
            require(step["ok"] and step["valid"] and step["max_mm"] < 1e-6, spec)
            require(abs(step["volume"]/ref["volume"]-1.) < 1e-8, spec)
            require(step["kinds"]["PLANE"] == planes and set(step["kinds"]) == {"PLANE", "CYLINDER"}, spec)
            require(len(step["trims"]) == step["edges"] and all(e["support"] for e in step["trims"]), spec)

        solid(row["occt"])
        outcomes[len(spec["order"]), spec["angle"], "refusal" if refused else "pass"] += 1
        for route in ("direct", "capture"):
            result = row[route]
            if refused:
                require(set(result) == {"refusal"} and "WatertightnessSwap" in result["refusal"], spec)
                continue
            solid(result["step"])
            if route == "capture":
                require(result["closed_oriented"] and valid(result["mesh"]), spec)
                require(abs(result["mesh"]["signed_mm3"]/ref["volume"]-1.) < .01, spec)
                require(result["analytic"] and analytical(result["seeding"]), spec)
                require(result["rates"].keys() == ref["rates"].keys(), spec)
                for key, rate in result["rates"].items():
                    errors.append(abs(rate/ref["rates"][key]-1.))
                    require(errors[-1] < .01, (spec, key, errors[-1]))
    print(data["extension"][:12], dict(outcomes), "slopes", len(errors), "max", max(errors))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    for name in ("old-pairs", "pairs"):
        path = args.folder/(name+".json")
        raw = path.read_bytes() if path.exists() else gzip.decompress(path.with_suffix(".json.gz").read_bytes())
        check(json.loads(raw))

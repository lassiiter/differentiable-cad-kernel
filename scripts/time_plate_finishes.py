"""Compare the two orderings of the same nominal editable plate features."""
import argparse
import json
import math
from pathlib import Path
import random
import resource
from statistics import median

from time_drilled_edges import sample
from validate_plate_finishes import header


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--pattern", action="store_true")
    args = parser.parse_args()
    if args.pattern:
        from validate_pattern_rims import plan, specs
        key = "reverse"
    else:
        from validate_plate_finishes import plan, specs
        key = "rim_first"
    cases = list(specs())
    programs = [plan(s) for s in cases]
    rng = random.Random(913019)
    data = dict(**header(), rows=[dict(spec=s, first=sample(p), repeats=[])
                                  for s, p in zip(cases, programs, strict=True)])
    for _ in range(8):
        for i in rng.sample(range(len(cases)), len(cases)):
            data["rows"][i]["repeats"].append(sample(programs[i]))
    data["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    args.output.write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")
    for rounded in (False, True):
        for first in (False, True):
            rows = [q for row in data["rows"] if row["spec"]["rounded"] == rounded
                    and row["spec"][key] == first for q in row["repeats"]]
            print(dict(rounded=rounded, **{key: first}, runs=len(rows),
                       **{k: median(q[k] for q in rows) for k in ("capture", "gradient", "step", "total")},
                       p95=sorted(q["total"] for q in rows)[math.ceil(.95*len(rows))-1]))
    print("peak KiB", data["peak_rss_kib"])

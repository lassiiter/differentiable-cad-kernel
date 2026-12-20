"""Time editable plate features with the nominal capture and retained STEP."""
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
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--pattern", action="store_true")
    mode.add_argument("--corners", action="store_true")
    mode.add_argument("--arc", action="store_true")
    mode.add_argument("--mounting", action="store_true")
    args = parser.parse_args()
    if args.mounting:
        from validate_mounting_rims import plan, specs
        key = "reverse"
    elif args.arc:
        from validate_arc_clearance import plan, specs
        key = None
    elif args.corners:
        from validate_corner_trims import plan, timed_specs as specs
        key = "reverse"
    elif args.pattern:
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
    group = "gap" if args.arc else "four" if args.corners else "rounded"
    for value in sorted({s[group] for s in cases}):
        for first in (False, True) if key else (None,):
            cols = {group: value}
            if key:
                cols[key] = first
            rows = [q for row in data["rows"] if all(row["spec"][k] == v for k, v in cols.items())
                    for q in row["repeats"]]
            if not rows:
                continue
            print(dict(**cols, runs=len(rows),
                       **{k: median(q[k] for q in rows) for k in ("capture", "gradient", "step", "total")},
                       p95=sorted(q["total"] for q in rows)[math.ceil(.95*len(rows))-1]))
    print("peak KiB", data["peak_rss_kib"])

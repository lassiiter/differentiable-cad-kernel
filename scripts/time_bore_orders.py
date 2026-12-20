"""Compare the cost of completing separated drilling and finishing histories."""

import argparse
import json
from pathlib import Path
import random
import resource
from statistics import median

from probe_bore_orders import cases, header, model
from time_bore_finish import sample


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--early-finish-only", action="store_true")
    args = parser.parse_args()
    specs = [s for s in cases(False) if s["order"] == "AFB" or not args.early_finish_only]
    programs = [model(s) for s in specs]
    data = dict(**header(), rows=[dict(spec=s, first=sample(p), repeats=[])
                                  for s, p in zip(specs, programs, strict=True)])
    rng = random.Random(8303)
    for _ in range(12):
        order = list(range(len(programs)))
        rng.shuffle(order)
        for i in order:
            data["rows"][i]["repeats"].append(sample(programs[i]))
    data["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    args.output.write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")
    for row in data["rows"]:
        s = row["spec"]
        print(s["order"], s["rounded"], s["treatment"],
              {k: median(r[k] for r in row["repeats"]) for k in row["first"]})

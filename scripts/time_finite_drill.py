"""Time fresh capture, reverse and retained STEP over all fixed finite-end inputs."""

import argparse
import json
from pathlib import Path
import resource

from time_cross_motion import trial
from validate_finite_drill import configurations, header, model


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    programs = [model(x, sign, False) for x, sign, _ in configurations(False)]
    first = [dict(case=i, **trial(p)) for i, p in enumerate(programs)]
    rows = [dict(case=i, repeat=j, **trial(p)) for j in range(5) for i, p in enumerate(programs)]
    result = dict(**header(), first=first, rows=rows,
                  peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    args.output.write_text(json.dumps(result, allow_nan=False, separators=(",", ":"))+"\n")

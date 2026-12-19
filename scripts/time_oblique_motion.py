"""Time fresh capture, reverse and retained STEP over all inclined development inputs."""

import argparse
import json
from pathlib import Path
import resource

from time_cross_motion import trial
from validate_oblique_motion import configurations, header, model


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    programs = [model(x, sign) for x, sign in configurations()]
    first = [dict(case=i, **trial(p)) for i, p in enumerate(programs)]
    rows = [dict(case=i, repeat=j, **trial(p)) for j in range(5) for i, p in enumerate(programs)]
    result = dict(**header(), first=first, rows=rows,
                  peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    args.output.write_text(json.dumps(result, allow_nan=False, separators=(",", ":"))+"\n")

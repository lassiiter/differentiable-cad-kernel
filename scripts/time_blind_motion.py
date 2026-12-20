"""Time fresh capture, reverse and retained STEP over both parameterizations of the fixed blind cuts."""

import argparse
import json
from pathlib import Path
import resource

from probe_blind_drill import build, cases
from time_cross_motion import trial
from validate_blind_motion import configurations, header, model


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    cases_arg = parser.add_mutually_exclusive_group()
    cases_arg.add_argument("--perpendicular", action="store_true")
    cases_arg.add_argument("--depth", action="store_true")
    args = parser.parse_args()
    if args.perpendicular:
        programs = [build(**row) for row in cases() if not row["tilt"]]
    elif args.depth:
        from probe_floor_slopes import inputs
        programs = [model(x, sign, rev) for rev in (False, True) for x, sign in inputs()]
    else:
        programs = [model(x, sign, rev) for rev in (False, True) for x, sign in configurations()]
    first = [dict(case=i, **trial(p)) for i, p in enumerate(programs)]
    rows = [dict(case=i, repeat=j, **trial(p)) for j in range(5) for i, p in enumerate(programs)]
    result = dict(**header(), perpendicular=args.perpendicular, depth=args.depth, first=first, rows=rows,
                  peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    args.output.write_text(json.dumps(result, allow_nan=False, separators=(",", ":"))+"\n")

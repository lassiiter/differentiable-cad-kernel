"""First and repeated capture, replay, reverse and STEP for longer histories."""

import argparse
import json
from pathlib import Path
import resource

from probe_four_drill_motion import header, histories, model
from time_separated_drills import measure


def programs():
    specs = list(histories())
    for j in [32, 80, 81, 82, 83, 104, 105, 106, 107]:
        for n in range(1, 5):
            yield dict(index=j, length=n, order=specs[j]["order"][:n]), model(specs[j], n)[0]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    fixtures = list(programs())
    result = dict(**header(), first=[measure(*f) for f in fixtures],
                  rows=[dict(repeat=j, **measure(*f)) for j in range(5) for f in fixtures],
                  peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    args.output.write_text(json.dumps(result, allow_nan=False, separators=(",", ":"))+"\n")

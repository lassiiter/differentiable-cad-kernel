"""Measure fixed and adaptive entrance schedules in separate processes."""
import argparse
import json
from pathlib import Path
import random
import resource

from time_cross_motion import trial
from validate_blind_motion import header, model


def inputs():
    for label, depth in (("shallow", -4.4), ("ordinary", 0.)):
        for reverse in (False, True):
            yield dict(label=label, x=[5., 1.5, .35, 8., 19., 13., -2., 0., depth, 10.],
                       sign=1, reverse=reverse)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--fixed", action="store_true")
    args = parser.parse_args()
    specs = list(inputs())
    programs = [model(**{k: s[k] for k in ("x", "sign", "reverse")}, fixed=args.fixed) for s in specs]
    data = dict(**header(), fixed=args.fixed, cases=specs, first=[trial(p) for p in programs], rows=[])
    draw = random.Random(881277)
    for repeat in range(5):
        for i in draw.sample(range(len(programs)), len(programs)):
            data["rows"].append(dict(case=i, repeat=repeat, **trial(programs[i])))
    data["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")

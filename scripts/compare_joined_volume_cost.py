"""Compare trial medians before and after across three timing runs."""

import argparse
from pathlib import Path
from statistics import median

from check_bore_study import require
from validate_joined_replay import load


def compare(folder):
    runs = [[load(folder, "time-"+phase+index) for phase in ("before", "after")]
            for index in ("", "2", "3")]
    for pair in runs:
        for reference, run in zip(runs[0], pair):
            require(all(run[k] == reference[k] for k in ("cpu", "extension", "study", "torch")), "timing build")
            require(len(run["rows"]) == 16, "cohort")
            for r, old in zip(run["rows"], runs[0][0]["rows"], strict=True):
                require(r["case"] == old["case"] and r["mesh"] == old["mesh"], "matched outputs")
                require(all(len(v) == 7 and min(v) > 0 for v in r["ns"].values()), "timings")
    for name in runs[0][1]["rows"][0]["ns"]:
        def elapsed(i, phase):
            return [median(pair[phase]["rows"][i]["ns"][name]) for pair in runs]
        values = [elapsed(i, 1) for i in range(16)]
        print(name, "candidate medians ns", list(map(median, zip(*values))))
        if name not in runs[0][0]["rows"][0]["ns"]:
            continue
        ratios = [[x/y for x, y in zip(v, elapsed(i, 0))] for i, v in enumerate(values)]
        print("paired median ratios", list(map(median, zip(*ratios))))
        print("above 1.10", [sum(r > 1.1 for r in series) for series in zip(*ratios)])
        print("above 1.10 throughout", [i for i, v in enumerate(ratios) if min(v) > 1.1])


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", type=Path)
    compare(ap.parse_args().folder)

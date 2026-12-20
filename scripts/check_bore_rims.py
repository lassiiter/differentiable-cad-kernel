"""Audit the bounded-edge safety result and separate refusals from successful builds."""

import argparse
from collections import Counter
import math
from pathlib import Path

from check_bore_study import require
from check_separated_motion import read
from probe_bore_rims import cases, displaced, outside


def accepted(row, key):
    step = row["step"]
    require(step["valid"] and step["solids"] == 1 and row["valid"], key)
    require(row["mesh"]["closed"] and row["mesh"]["disagree"] == 0, key)
    require(abs(step["error"] - abs(step["volume"] / row["target"] - 1)) < 1e-12, key)


def refused(row, key, reason):
    require(reason in row["refusal"] and row["step"] == {"refusal": row["refusal"]}, key)
    require(not {"mesh", "seeding", "rates", "exception"}.intersection(row), key)


def check(folder):
    counts = Counter()
    for prior, current, specs in (("baseline", "guard", cases()),
                                  ("old-draw", "draw", displaced(811303)),
                                  ("old-outer", "outer", outside())):
        before, after = read(folder, prior), read(folder, current)
        require(before["extension"] != after["extension"], current)
        for i, (spec, old, new) in enumerate(zip(specs, before["rows"], after["rows"], strict=True)):
            key = (current, i)
            for row in (old, new):
                require(all(row[k] == v for k, v in spec.items()), key)
                ref = row["occt"]
                require(ref["solids"] == 1 and ref["valid"] and ref["error"] < 1e-9, key)
                require(row["target"] == old["target"] and row["slope"] == old["slope"], key)
            if spec["treatment"] == "plain" or spec.get("outside"):
                if spec.get("outside") and spec["rounded"]:
                    for row in (old, new):
                        refused(row, key, "all 1 targeted edge(s) failed")
                    counts["outside_refusals"] += 1
                    continue
                for row in (old, new):
                    accepted(row, key)
                    require(row["step"]["error"] < 1e-6, key)
                    require(math.dist(row["step"]["centroid"], row["occt"]["centroid"]) < 1e-5, key)
                    require(abs(row["rates"][0] / (-40*math.pi) - 1) < .01, key)
                    if spec.get("outside"):
                        require(abs(row["rates"][1] / row["slope"] - 1) < .01, key)
                    else:
                        require(row["step"]["kinds"] == row["occt"]["kinds"], key)
                require(old["step"]["kinds"] == new["step"]["kinds"], key)
                require(abs(old["step"]["volume"] - new["step"]["volume"]) < 1e-8, key)
                counts["outside_built" if spec.get("outside") else "plain"] += 1
                continue
            feature = "CONE" if spec["treatment"] == "chamfer" else "TORUS"
            require(new["occt"]["kinds"][feature] == 1, key)
            if spec["rounded"]:
                refused(old, key, "all 1 targeted edge(s) failed")
                counts["old_refused"] += 1
            else:
                accepted(old, key)
                require(old["step"]["error"] > 1e-6 and feature not in old["step"]["kinds"], key)
                require(abs(old["rates"][1] / old["slope"] - 1) > .01, key)
                counts["old_wrong"] += 1
            refused(new, key, "curved boundary")
            counts["new_refused"] += 1
    require(counts == dict(plain=2, outside_built=2, outside_refusals=2,
                           old_refused=8, old_wrong=8, new_refused=16), counts)
    print(dict(counts))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)

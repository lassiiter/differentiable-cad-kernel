"""Quantify which fresh layouts changed on a fixed set of center and radius edits."""

import argparse
from itertools import product
import json
from pathlib import Path

from check_bore_study import require
from probe_bore_switches import cases


def changes(report, oblique):
    count = 8 if oblique else 16
    require((report["first"], report["count"], report.get("oblique", False)) ==
            (704000, count, oblique), "wrong screen")
    expected = set(product(range(5, 11), (-1e-5, 1e-5)))
    changed = set()
    for r, case in zip(report["rows"], cases(704000, count, oblique), strict=True):
        seed, i, x = case
        label = seed, i
        require((r["seed"], r["id"], r["x"], r["reverse"]) == (seed, i, x, bool(i % 2)), label)
        failed = {(e["param"], e["delta"]) for e in r["failures"]}
        require(failed <= expected and len(failed) == len(r["failures"]) == 12-r["passed"], label)
        for e in r["failures"]:
            require("error" not in e and not (e["faces"] and e["attrs"]), (label, e))
        changed.update((seed, i, param, delta) for param, delta in failed)
    return changed


def compare(previous, candidate, oblique):
    reports = [json.loads(p.read_text()) for p in (previous, candidate)]
    require(reports[0]["sha256"] != reports[1]["sha256"], "same build")
    old, new = [changes(r, oblique) for r in reports]
    total = 12*len(reports[0]["rows"])
    print("edits", total, "before", len(old), "after", len(new),
          "resolved", len(old-new), "introduced", len(new-old), "both", len(old & new),
          "affected stocks", len({a[:2] for a in new}))
    if not oblique:
        require(len(new) < len(old), "no reduction on the development screen")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("previous", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--oblique", action="store_true")
    args = parser.parse_args()
    compare(args.previous, args.candidate, args.oblique)

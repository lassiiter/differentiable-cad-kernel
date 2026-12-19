"""Require the same attempted steps, unchanged default results and safe indexed trials."""

import argparse
from collections import Counter
import json
from pathlib import Path

from check_bore_study import require
from validate_mesh_guard import inputs


def check(folder, independent):
    names = (("independent-default", "independent-guarded") if independent
             else ("guard-default", "guard-after"))
    control, guarded = [json.loads((folder/(name+".json")).read_text()) for name in names]
    require(control["sha256"] == guarded["sha256"], "inconsistent builds")
    for report, flag in ((control, False), (guarded, True)):
        require(report["guarded"] == flag and report["independent"] == independent, "trial settings")
    prev = None
    if not independent:
        prev = json.loads((folder/"guard-before.json").read_text())
        require(prev["sha256"] != control["sha256"] and not prev["guarded"], "baseline build")
        require(len(prev["rows"]) == len(control["rows"]), "baseline size")
    expected = list(inputs(independent))
    require(len(expected) == (384 if independent else 115), "cohort size")
    backtracks = Counter()
    for i, (case, a, b) in enumerate(zip(expected, control["rows"], guarded["rows"], strict=True)):
        require(all(a[k] == b[k] == v for k, v in case.items()), i)
        require(all(a[k] == b[k] for k in ("axis", "vertex", "full_aligned")), i)
        require(all(r["ok"] and r["agreement"] and r["same_signature"] for r in (a, b)), i)
        if prev is not None:
            before = prev["rows"][i]
            require(all(a[k] == v for k, v in before.items() if k != "ms"), i)
        require(a["backtracks"] == a["layout_rejections"] == 0 and
                a["final_aligned"] == a["full_aligned"] and a["calls"] == [True, a["full_aligned"]], i)
        require(abs(a["step"]-case["delta"]) < 1e-10, i)
        n = b["backtracks"]
        require(0 <= n <= 8 and n == b["layout_rejections"] and (n == 0) == b["full_aligned"], i)
        require(b["final_aligned"] and b["calls"] == ([True, True] if n < 8 else [True]), i)
        require(abs(b["step"]-(a["step"]/(2**n) if n < 8 else 0.)) < 1e-12, i)
        backtracks[n] += 1
    print(names, len(expected), "proposals, guarded backtracks", dict(sorted(backtracks.items())))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    for flag in (False, True):
        check(args.folder, flag)

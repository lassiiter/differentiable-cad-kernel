"""Recheck the full narrow-web matrix, retaining every failed edit in the denominator."""

import argparse
import hashlib
from pathlib import Path
from statistics import median

import numpy as np

from validate_three_bores import reference
from check_bore_study import require
from check_divider import cost, edits, load, motion
from check_three_bores import check as orders
from validate_divider import cases, CONFIRMATION, SEED
from validate_divider_guard import inputs
from validate_narrow_web import sweep
from verify_kernel_rechecks import verify


def static(path):
    rows = load(path)["rows"]
    areas = []
    for r, case in zip(rows, sweep(), strict=True):
        require(all(r[k] == v for k, v in case.items()), path)
        require(r["ok"] and r["native_ok"] and r["step_ok"], case)
        s = r["step"]
        require(s["valid"] and s["volume_rel"] < 1e-6 and s["center_mm"] < 1e-5
                and s["inner_loops"] == [3, 3], case)
        data = r["result"]
        require(data["loops"] == 2 and data["stations"] == 0, case)
        for n, mesh in zip((24, 48), data["rows"], strict=True):
            require(mesh["segments"] == n and mesh["paired"] and mesh["same_buffers"]
                    and mesh["shared"] == 3*384+4*n and mesh["min_area_mm2"] > 0
                    and mesh["disagree"] == mesh["seeding"]["probes"] == mesh["seeding"]["fallback"] == 0, case)
            areas.append(mesh["min_area_mm2"])
    print(path, len(rows), "minimum area", min(areas), "worst volume and center",
          max(r["step"]["volume_rel"] for r in rows), max(r["step"]["center_mm"] for r in rows))


def accuracy(d, names=("sweep-before", "initial/sweep", "sweep")):
    # Additional diagnostic. Use all fresh meshes, even across layout changes.
    # The volume integral is polynomial in tool center and radius.
    results = {}
    for name in names:
        for row in load(d/(name+".json"))["rows"]:
            stats = results.setdefault((name, row["segments"]), ([], [], []))
            for plus, minus in zip(row["edits"][::2], row["edits"][1::2], strict=True):
                step = plus["step_mm"]
                unit = np.eye(len(row["x"]))[plus["parameter"]]
                x = np.array(row["x"])
                derivative = reference(x+1e-20j*unit)[0].imag/1e-20
                for e in (plus, minus):
                    expected = reference(x+e["step_mm"]*unit)[0]
                    stats[0].append(abs(e["fresh"]["signed_mm3"]/expected-1))
                    stats[1].append(e["fresh"]["min_cos"])
                slope = (plus["fresh"]["signed_mm3"]-minus["fresh"]["signed_mm3"])/(2*step)
                stats[2].append(abs(slope-derivative))
    for key, (volume, cosine, slope) in results.items():
        print(key, "relative volume median/max", median(volume), max(volume),
              "min cosine median/min", median(cosine), min(cosine),
              "slope error mm2 median/max", median(slope), max(slope))


def stable(path, placements, expected):
    counts, failed = edits(path, placements)
    require(counts["pass"] == expected and not failed, path)
    probes = [e for r in load(path)["rows"] for e in r["edits"]]
    print("min cosine", min(e["fresh"]["min_cos"] for e in probes),
          "worst replay", {k: max(e["replay"][k] for e in probes) for k in ("position_mm", "normal")})


def check(d):
    original = Path("docs/results/moving-divider")
    spacing = load(d/"spacing.json")["rows"]
    for a, b in zip(spacing, load(original/"spacing.json")["rows"], strict=True):
        require(a["x"] == b["x"] and a["order"] == b["order"] and a["ok"], a)
    initial = d/"initial"
    stable(initial/"after.json", spacing, 192)
    stable(initial/"reserved.json", cases(True, SEED), 384)
    stable(initial/"confirmation.json", cases(True, CONFIRMATION), 384)
    require(motion(initial/"motion.json") == 112, "initial motion")
    static(initial/"static.json")
    counts, failed = edits(initial/"sweep.json", sweep())
    require(counts == {"pass": 1871, "layout": 1} and failed == [(31, 48, 11, 5e-6)], "initial sweep")
    stable(d/"after.json", spacing, 192)
    stable(d/"reserved.json", cases(True, SEED), 384)
    before = d/"confirmation-before.json"
    counts, failures = edits(before, cases(True, CONFIRMATION))
    require(counts == {"pass": 373, "layout": 11}, before)
    require(failures == edits(original/"confirmation.json", cases(True, CONFIRMATION))[1], before)
    stable(d/"confirmation.json", cases(True, CONFIRMATION), 384)
    require(motion(d/"motion.json") == 112, "motion")
    for name in ("static-before", "static"):
        static(d/(name+".json"))
    edits(d/"sweep-before.json", sweep())
    stable(d/"sweep.json", sweep(), 1872)
    accuracy(d)
    for name in ("independent-before", "initial/independent", "independent"):
        counts, crossings = edits(d/(name+".json"), cases(True, 295817))
        require(sum(counts.values()) == 384, name)
    source = d/"independent.json"
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    diag, trials = [load(d/(name+".json")) for name in ("switches", "independent-guard")]
    for report in (diag, trials):
        require(report["source_sha256"] == digest and report["sha256"] == load(source)["sha256"], source)
    changes = [(r, e) for r in diag["rows"] for e in r["changes"]]
    for (r, e), key in zip(changes, crossings, strict=True):
        require((r["id"], r["segments"], e["parameter"], e["step_mm"]) == key, key)
        require(e["same_signature"] and not e["same_layout"] and e["position_mm"] < 1e-7, key)
        require(len(e["added"]) == len(e["removed"]) > 0
                and all(z == 0 for side in ("added", "removed") for t in e[side] for z in t["z_mm"]), key)
    expected = (r for r in inputs(source) if r["crossing"])
    for case, r in zip(expected, trials["rows"], strict=True):
        require(all(r[k] == v for k, v in case.items()) and r["ok"] and not r["full_aligned"], case)
        if case["guarded"]:
            require(all(r["calls"]) and r["final_aligned"] and 0 < r["layout_rejections"] == r["backtracks"], r)
    print("independent crossings", len(changes), "backtracks",
          [r["backtracks"] for r in trials["rows"] if r["guarded"]])
    guard = load(d/"guard.json")
    source = original/"confirmation.json"
    require(guard["source_sha256"] == hashlib.sha256(source.read_bytes()).hexdigest(), "guard")
    for case, r in zip(inputs(source), guard["rows"], strict=True):
        require(r["ok"] and all(r[k] == v for k, v in case.items()), case)
        require(r["full_aligned"] and r["final_aligned"] and r["agreement"] and all(r["calls"])
                and r["layout_rejections"] == r["backtracks"] == 0 and abs(r["step"]-r["delta"]) < 1e-10, case)
    print("full proposals", len(guard["rows"]))
    orders(d/"orders")
    for group in ("single", "squares", "mixed", "bores"):
        verify(d/(group+".json"))
    cost(d)
    capture = load(d/"capture.json")
    for axis in (0, 1):
        for key in ("baseline", "current"):
            require(capture[key]["inputs"][axis]["x"] == list(cases(False))[axis]["x"], key)
        ms = [r["ms"] for r in capture["rows"] if r["axis"] == axis]
        require([r["batch"] for r in capture["rows"] if r["axis"] == axis] == list(range(12)), axis)
        ratios = [median(r["current"]["warm"])/median(r["baseline"]["warm"]) for r in ms]
        print("capture axis", axis, "median ratio", median(ratios), "range", min(ratios), max(ratios))

    return counts["pass"] == 384


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    raise SystemExit(int(not check(parser.parse_args().directory)))

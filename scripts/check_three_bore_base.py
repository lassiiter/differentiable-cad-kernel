"""Recheck the three-bore base results and the separate roof capture misses."""

import argparse
import hashlib
import itertools
from pathlib import Path
from statistics import median

from check_bore_study import require
from check_divider import cost, edits, load, motion
from check_narrow_web import stable, static
from check_three_bores import check as orders
from inspect_base_strips import inputs as footprints
from probe_staggered_roofs import cases as staggered
from validate_base_anchors import cases as bisectors
from validate_divider import cases, CONFIRMATION, SEED
from validate_divider_guard import inputs
from validate_narrow_web import sweep
from validate_opening_replay import valid
from validate_staggered_motion import cases as staggered_motion
from verify_kernel_rechecks import verify

RESULTS = Path(__file__).resolve().parents[1]/"docs/results"
OLD = RESULTS/"narrow-web"
REFUSAL = "multiple openings require a conforming trimmed graph grid"


def matches(row, case):
    return all(row[k] == v for k, v in case.items())


def anchors(d):
    for name in ("anchors-before", "initial/anchors", "anchors"):
        rows = load(d/(name+".json"))["rows"]
        changed = []
        for row, case in zip(rows, bisectors(), strict=True):
            require(matches(row, case), case)
            if case["axis"] == 0 and case["station"] >= 17 and case["segments"] == 24:
                require(not row["ok"] and REFUSAL in row["error"], case)
                continue
            require(all(valid(q) for q in row["fresh"]+row["rounded"]), case)
            for key in ("forward", "reverse"):
                q = row[key]
                require(q["same_signature"] and valid(q["mesh"]), case)
                if name == "initial/anchors":
                    require(not q["same_indices"] and not q["ok"], case)
                else:
                    require(q["same_indices"] and q["ok"] and max(q["position_mm"], q["normal"]) < 1e-7, case)
            if name == "initial/anchors":
                require(row["changed"] > 0 and not row["ok"] and not row["same_layout"] and row["base_only"], case)
                changed.append(row["changed"])
            else:
                require(row["changed"] == 0 and row["ok"] and row["same_layout"], case)
        print(name, sum(q["ok"] for q in rows), "/", len(rows), "including two refused",
              (min(changed), max(changed)) if changed else "")


def strips(d):
    old, new = (load(d/name)["rows"] for name in ("strips-before.json", "strips.json"))
    for a, b, case in zip(old, new, footprints(), strict=True):
        require(a["outside"] == b["outside"], case)
        for r in (a, b):
            require(matches(r, case) and r["ok"] and r["triangles"] == 1160, case)
            for key, limit in (("precise", 1e-9), ("rounded", 1e-4)):
                q = r[key]
                require(q["error_mm2"] < limit and q["min_area_mm2"] > 0
                        and 0 < q["min_quality"] <= q["median_quality"] <= 1, case)
    print("changed base meshes", sum(a["base"] != b["base"] for a, b in zip(old, new)), "/", len(new))
    for key in ("precise", "rounded"):
        for k in ("error_mm2", "min_area_mm2", "min_quality", "median_quality"):
            print(key, k, *[(min(q), median(q), max(q)) for q in ([r[key][k] for r in g] for g in (old, new))])


def stagger(d):
    old, new, native = (load(d/f"stagger{suffix}.json")["rows"] for suffix in ("-before", "-after", ""))
    failed = []
    require(old == new, "staggered capture outcomes")
    for r, a, case in zip(native, new, staggered(), strict=True):
        require(matches(r, case) and matches(a, case), case)
        step = r["step"]
        require(r["step_ok"] and step["valid"] and step["inner_loops"] == [3, 3]
                and step["volume_rel"] < 1e-6 and step["center_mm"] < 1e-5, case)
        good = True
        for n, q, c in zip((24, 48), r["result"]["rows"], a["captures"], strict=True):
            require(n == q["segments"] == c["segments"] and q["paired"] and q["same_buffers"]
                    and q["shared"] == 3*384 + 4*n and q["min_area_mm2"] > 0 and q["disagree"] == 0, case)
            # Axis X has two close neighbors. The second gap in Y,
            # measured in grid cells, determines whether the existing
            # preliminary split can separate its overlapping boxes.
            x = case["x"]
            gap_cells = (x[9]-x[10]-x[12]-x[13])*n/(10*(1-2/(n+2)**2))
            if case["axis"] == 0 and gap_cells <= .5:
                require(REFUSAL in c["error"] and REFUSAL in q["capture_error"], case)
                failed.append((r["station"], n))
                good = False
            else:
                require(c["vertices"] > 0 and c["triangles"] > 0
                        and q["seeding"]["probes"] == q["seeding"]["fallback"] == 0, case)
        require(r["ok"] == r["native_ok"] == a["ok"] == good, case)
    require(len(failed) == 20, "roof refusals")
    print("staggered roofs", len(native), "STEP passes,", len(failed), "capture refusals in", 2*len(native))


def roof_motion(path, *, seed=None, available=22, switch=None):
    data = load(path)
    require(data["seed"] == seed, path)
    probes = []
    passed = 0
    placements = staggered_motion(seed is not None, seed)
    for r, (case, n) in zip(data["rows"], itertools.product(placements, (24, 48)), strict=True):
        require(matches(r, case) and r["segments"] == n, case)
        if "edit_error" in r:
            require(not r["ok"] and REFUSAL in r["edit_error"] and REFUSAL in r["motion_error"], case)
            continue
        changed = switch == (case["id"], n)
        require(r["ok"] != changed, case)
        trials = itertools.product((11, 12, 13), (5e-6, -5e-6, 1e-6, -1e-6))
        for e, key in zip(r["edits"], trials, strict=True):
            require(key == (e["parameter"], e["step_mm"]), case)
            q = e["replay"]
            if changed and key in ((11, 5e-6), (13, 5e-6)):
                require(not e["ok"] and not e["same_layout"] and not q["same_indices"]
                        and q["same_signature"] and valid(e["fresh"]) and valid(q["mesh"]), case)
                continue
            require(e["ok"] and e["same_layout"], case)
            require(valid(e["fresh"]) and valid(q["mesh"]) and q["same_signature"] and q["same_indices"]
                    and max(q["position_mm"], q["normal"]) < 1e-7, case)
            passed += 1
        m = r["motion"]
        stats = m["seeding"]
        require(m["ok"] != changed and stats["local_probe_steps"] == stats["full_fallback_params"] == 0, case)
        for q, (h, i) in zip(m["probes"], itertools.product((5e-6, 1e-6), range(7)), strict=True):
            require((q["h"], q["direction"]) == (h, i), case)
            if changed and h == 5e-6 and i in (3, 5, 6):
                require(not q["ok"] and "invalid or changed fresh layout" in q["error"], case)
                continue
            require(q["ok"]
                    and len(q["errors"]) == 7 and max(q["errors"].values()) < 1e-6, case)
            probes.append(q)
    expected = (12*available, 14*available) if switch is None else (12*available-2, 14*available-3)
    require((passed, len(probes)) == expected, path)
    print(path, passed, "edits out of 384,", len(probes), "motion checks out of 448, worst",
          max(max(q["errors"].values()) for q in probes))


def guard(path, source, *, crossing_only=True, baseline=False):
    data = load(path)
    require(data["source_sha256"] == hashlib.sha256(source.read_bytes()).hexdigest(), path)
    cases = (r for r in inputs(source) if not crossing_only or r["crossing"])
    for row, case in zip(data["rows"], cases, strict=True):
        require(matches(row, case) and row["ok"] and row["agreement"] and row["same_signature"], case)
        require(row["full_aligned"] != baseline, case)
        if baseline and not row["guarded"]:
            require(not row["final_aligned"] and not all(row["calls"]), case)
            continue
        require(row["final_aligned"] and all(row["calls"]) and row["layout_rejections"] == row["backtracks"], case)
        if baseline:
            require(0 < row["backtracks"] and abs(row["step"]) < abs(row["delta"]), case)
        else:
            require(row["backtracks"] == 0 and abs(row["step"]-row["delta"]) < 1e-10, case)
    print(path, len(data["rows"]), "steps, guarded backtracks",
          sum(r["backtracks"] for r in data["rows"] if r["guarded"]))


def matrix(d):
    for folder in (d/"initial", d):
        for name, seed in (("independent", 295817), ("base", 839167)):
            stable(folder/f"{name}.json", cases(True, seed), 384)
        guard(folder/"guard.json", OLD/"independent.json")
        guard(folder/"old-guard.json", RESULTS/"moving-divider/confirmation.json", crossing_only=False)
        static(folder/"static.json")
    stable(d/"base-before.json", cases(True, 839167), 384)
    source = d/"extra-before.json"
    counts, failed = edits(source, cases(True, 638021))
    require(counts == {"pass": 380, "layout": 4}, source)
    diag = load(d/"extra-switches.json")
    require(diag["source_sha256"] == hashlib.sha256(source.read_bytes()).hexdigest(), source)
    changes = [(r, e) for r in diag["rows"] for e in r["changes"]]
    for key, (r, e) in zip(failed, changes, strict=True):
        require(key == (r["id"], r["segments"], e["parameter"], e["step_mm"]), key)
        require(e["same_signature"] and not e["same_layout"] and e["position_mm"] < 1e-7, key)
        require(len(e["added"]) == len(e["removed"]) == 4 and
                all(z == 0 for t in e["added"]+e["removed"] for z in t["z_mm"]), key)
    guard(d/"extra-guard.json", source)
    stable(d/"extra.json", cases(True, 638021), 384)
    baseline = d/"independent-before.json"
    counts, failures = edits(baseline, cases(True, 295817))
    require(counts == {"pass": 374, "layout": 10}, baseline)
    changes = load(d/"switches-before.json")
    require(changes["rows"] == load(OLD/"switches.json")["rows"] and
            changes["source_sha256"] == hashlib.sha256(baseline.read_bytes()).hexdigest(), baseline)
    require(failures == [(r["id"], r["segments"], q["parameter"], q["step_mm"])
                         for r in changes["rows"] for q in r["changes"]], "failure locations")
    guard(d/"guard-before.json", OLD/"independent.json", baseline=True)
    spacing = load(d/"spacing.json")["rows"]
    for row, prior in zip(spacing, load(OLD/"spacing.json")["rows"], strict=True):
        require(row["x"] == prior["x"] and row["order"] == prior["order"] and row["ok"], row)
    stable(d/"after.json", spacing, 192)
    stable(d/"reserved.json", cases(True, SEED), 384)
    stable(d/"confirmation.json", cases(True, CONFIRMATION), 384)
    stable(d/"sweep.json", sweep(), 1872)
    require(motion(d/"motion.json") == 112, "motion")


def controls(d):
    orders(d/"orders")
    previous = RESULTS/"prism-motion"
    for name in ("bores", "squares", "mixed", "single"):
        path = d/f"{name}.json"
        a, b = (load(p)["rechecks"] for p in (path, previous/path.name))
        require(set(a) == set(b) and all(a[k]["source_sha256"] == b[k]["source_sha256"] for k in a), name)
        verify(path)
    for name in ("paired-control", "native-control", "audit-failures"):
        path = d/f"{name}.json"
        require(load(path)["rows"] == load(previous/path.name)["rows"], name)


def timings(d):
    cost(d)
    for n in (24, 48):
        report = load(d/f"capture-{n}.json")
        require(report["segments"] == n and report["stage"] == "capture", n)
        require(report["baseline"]["inputs"] == report["current"]["inputs"], n)
        for label, name in (("baseline", "before"), ("current", "after")):
            require(report[label]["sha256"] == load(d/f"{name}-1.json")["sha256"], name)
        require(len(report["rows"]) == 24, n)
        for axis in (0, 1):
            require(report["current"]["inputs"][axis]["x"] == list(cases(False))[axis]["x"], axis)
            rows = [r for r in report["rows"] if r["axis"] == axis]
            require([r["batch"] for r in rows] == list(range(12)), axis)
            for r in rows:
                require(all(len(q["warm"]) == 5 and min(q["warm"]) > 0 for q in r["ms"].values()), axis)
            ratios = [median(r["ms"]["current"]["warm"])/median(r["ms"]["baseline"]["warm"]) for r in rows]
            print(n, axis, "paired", median(ratios), min(ratios), max(ratios))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    parser.add_argument("--base-only", action="store_true")
    args = parser.parse_args()
    anchors(args.directory)
    stagger(args.directory)
    roof_motion(args.directory/"stagger-motion.json")
    strips(args.directory)
    matrix(args.directory)
    if not args.base_only:
        controls(args.directory)
        timings(args.directory)
    print("Three-bore base checks passed. The separate staggered roof gate is still open.")

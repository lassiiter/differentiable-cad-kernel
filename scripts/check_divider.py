"""Compare each placement, direction and cost sample on both sides of the divider change."""

import argparse
from collections import Counter
import hashlib
import itertools
import json
from pathlib import Path
from statistics import median

from check_bore_study import require
from check_three_bores import check as check_orders
from validate_divider import cases, CONFIRMATION, SEED
from validate_divider_guard import inputs
from validate_opening_replay import valid


def load(path):
    return json.loads(path.read_text())


def edits(path, inputs):
    rows = load(path)["rows"]
    counts = Counter()
    gaps = []
    failed = []
    for row, (case, n) in zip(rows, itertools.product(inputs, (24, 48)), strict=True):
        require(row["segments"] == n and row["x"] == case["x"] and row["order"] == case["order"], path)
        if "id" in case:
            require(row["id"] == case["id"] and row["axis"] == case["axis"], path)
        if "edits" not in row:
            require(not row["ok"] and "error" in row, path)
            counts["unavailable"] += 12
            continue
        probes = row["edits"]
        for e, (i, h) in zip(probes, itertools.product((11, 12, 13), (5e-6, -5e-6, 1e-6, -1e-6)), strict=True):
            require((e["parameter"], e["step_mm"]) == (i, h), path)
            q = e.get("replay", {})
            if "error" in e:
                outcome = "error"
            elif not valid(e["fresh"]):
                outcome = "invalid fresh"
            elif "errors" in q:
                outcome = "refused"
            elif not valid(q["mesh"]):
                outcome = "invalid replay"
            elif not (q["same_signature"] and q["same_indices"] and e["same_layout"]):
                outcome = "layout"
            elif max(q["position_mm"], q["normal"]) >= 1e-7:
                outcome = "drift"
            else:
                outcome = "pass"
            require(e["ok"] == (outcome == "pass"), (path, outcome, e))
            counts[outcome] += 1
            if not e["ok"]:
                failed.append((row.get("id"), n, i, h))
        require(row["ok"] == all(e["ok"] for e in probes), path)
        for plus, minus in zip(probes[::2], probes[1::2], strict=True):
            if all("mesh" in e.get("replay", {}) for e in (plus, minus)):
                def difference(e):
                    return e["fresh"]["signed_mm3"] - e["replay"]["mesh"]["signed_mm3"]
                a, b = difference(plus), difference(minus)
                gaps.append((max(abs(a), abs(b)), abs(a-b)/(2*plus["step_mm"])))
    print(path, len(rows), dict(counts), "max volume and slope deltas",
          [max(g) for g in zip(*gaps)])
    return counts, failed


def motion(path):
    maxima = []
    rejected = passed = 0
    for row, (case, n) in zip(load(path)["rows"], itertools.product(cases(False), (24, 48)), strict=True):
        require(row["segments"] == n and row["x"] == case["x"] and row["order"] == case["order"], path)
        stats = row["seeding"]
        require(stats["local_probe_steps"] == stats["full_fallback_params"] == 0, path)
        for p, (h, i) in zip(row["probes"], itertools.product((5e-6, 1e-6), range(7)), strict=True):
            require((p["h"], p["direction"]) == (h, i), path)
            if "error" in p:
                require(not p["ok"], path)
                rejected += 1
            else:
                errors = p["errors"]
                require(len(errors) == 7 and p["ok"] == (max(errors.values()) < 1e-6), path)
                maxima.append(errors)
                passed += p["ok"]
    print(path, "passed", passed, "rejected", rejected, "median and max",
          {k: (median(e[k] for e in maxima), max(e[k] for e in maxima)) for k in maxima[0]})
    return passed


def cost(directory):
    trials = [[load(directory/f"{group}-{i}.json") for i in (1, 2, 3)] for group in ("before", "after")]
    for group in trials:
        for t in group:
            require(len(t["rows"]) == 2 and t["sha256"] == group[0]["sha256"], "cost build")
        print("RSS MiB", [t["peak_rss_kib"]/1024 for t in group])
    for i, n in enumerate((24, 48)):
        groups = [[t["rows"][i] for t in group] for group in trials]
        for row in itertools.chain(*groups):
            require(row["segments"] == n and row["x"] == next(cases(False))["x"] and row["ok"], "cost")
        for k in ("build_step", "capture", "replay", "normals", "velocity", "reverse"):
            times = [[r["ms"][k]["warm"] for r in group] for group in groups]
            require(all(len(x) == 5 for x in itertools.chain(*times)), "cost samples")
            values = [sorted(median(x) for x in group) for group in times]
            print(n, k, "medians and ranges", *values, "ratio", values[1][1]/values[0][1])


def check_crossings(directory, failures):
    source = directory/"confirmation.json"
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    diag, guard = (load(directory/(name+".json")) for name in ("switches", "guard"))
    for r in (diag, guard):
        require(r["source_sha256"] == digest and r["sha256"] == load(source)["sha256"], "diagnostic source")
    changes = [(r, e) for r in diag["rows"] for e in r["changes"]]
    for (r, e), key in zip(changes, failures, strict=True):
        require((r["id"], r["segments"], e["parameter"], e["step_mm"]) == key, key)
        require(e["same_signature"] and not e["same_layout"] and e["position_mm"] < 1e-7
                and len(e["added"]) == len(e["removed"]) > 0, key)
    for case, g in zip(inputs(source), guard["rows"], strict=True):
        require(g["ok"] and all(g[k] == v for k, v in case.items()), case)
        require(g["full_aligned"] != case["crossing"] and g["agreement"], case)
        if case["guarded"]:
            require(g["final_aligned"] and all(g["calls"]) and g["layout_rejections"] == g["backtracks"]
                    and (0 < g["backtracks"] < 8 if case["crossing"] else g["backtracks"] == 0), case)
    print("crossings", len(changes), "bisections", sum(r["backtracks"] for r in guard["rows"] if r["guarded"]))


def check(directory):
    spacing = load(directory/"spacing.json")["rows"]
    original = load(directory.parent/"three-bores"/"spacing.json")["rows"]
    require(len(spacing) == 8 and all(r["ok"] for r in spacing), "static spacing")
    for a, b in zip(spacing, original, strict=True):
        require(a["x"] == b["x"] and a["order"] == b["order"], "spacing inputs")
    for path in (directory/"before.json", directory/"initial"/"after.json",
                 directory/"trial"/"after.json", directory/"after.json"):
        counts, _ = edits(path, spacing)
    require(counts["pass"] == 192, "spacing edits")
    for path in (directory/"motion-before.json", directory/"initial"/"motion.json",
                 directory/"trial"/"motion.json", directory/"motion.json"):
        passed = motion(path)
    require(passed == 112, "motion")
    for path in (directory/"reserved-before.json", directory/"initial"/"reserved.json",
                 directory/"trial"/"reserved.json", directory/"reserved.json"):
        counts, _ = edits(path, cases(True, SEED))
    require(counts["pass"] == 384, "reserved placements")
    for path in (directory/"confirmation-before.json", directory/"confirmation.json"):
        counts, failures = edits(path, cases(True, CONFIRMATION))
    print("confirmation failures", failures)
    check_crossings(directory, failures)
    check_orders(directory/"orders")
    cost(directory)
    return counts["pass"] == 384


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    raise SystemExit(int(not check(parser.parse_args().directory)))

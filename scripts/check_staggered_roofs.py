"""Verify staggered three-bore captures, geometry, derivatives and earlier controls."""

import argparse
import hashlib
import json
from pathlib import Path
from statistics import median

from check_bore_study import require
from check_divider import load
from check_narrow_web import accuracy, stable
from check_three_bore_base import guard, matches, REFUSAL, RESULTS, roof_motion, timings
from probe_staggered_roofs import cases
from validate_base_anchors import cases as bisectors
from validate_opening_replay import valid
from validate_staggered_motion import cases as placements, CONFIRMATION, SEED
from verify_kernel_rechecks import compare, verify

PREVIOUS = RESULTS/"three-bore-base"
CONTROLS = (
    "reserved", "confirmation", "sweep", "independent", "motion", "base", "extra",
    "guard", "old-guard", "extra-guard", "strips", "static",
    "orders/dev", "orders/reserved", "orders/controls", "orders/flat", "orders/native-dev",
    "orders/native-reserved",
)
BUILD = {"revision", "sha256", "peak_rss_kib", "native_sha256", "binary_hash"}


def controls(manifest, raw):
    if raw is not None:
        records = {}
        for name in CONTROLS:
            source = PREVIOUS/(name+".json")
            data = source.read_bytes()
            report = json.loads(data)
            record = dict(header={k: v for k, v in report.items() if k in BUILD},
                          source_sha256=hashlib.sha256(data).hexdigest())
            if "ms" in report["rows"][0]:
                record["ms"] = []
            records[name] = compare(raw, name, record, report, source, manifest)
        with manifest.open("x") as f:
            json.dump(dict(rechecks=records), f, indent=2, allow_nan=False)
            f.write("\n")
    verify(manifest)
    records = load(manifest)["rechecks"]
    require(set(records) == set(CONTROLS), "missing control")
    # Only build metadata and per-row timings can vary. Resolve every
    # reference to the original verified file before reusing its fields.
    for name, rec in records.items():
        path = PREVIOUS/(name+".json")
        require((manifest.parent/rec["source"]).resolve() == path, name)
        require(set(rec["header"]) == BUILD.intersection(load(path)), name)
        require(set(rec) == {"source", "source_sha256", "after_sha256", "header"} |
                ({"ms"} if name.endswith("guard") else set()), name)
    for name in ("spacing", "after"):
        path = manifest.parent/(name+".json")
        if raw is not None:
            with path.open("xb") as f:
                f.write((raw/path.name).read_bytes())
        prior = load(PREVIOUS/path.name)["rows"]
        rows = load(path)["rows"]
        for old, current in zip(prior, rows, strict=True):
            require(current["x"] == old["x"] and current["order"] == old["order"] and current["ok"], name)
            if current["x"][11:13] != [6.02, 3.1]:
                require(current == old, name)
            elif name == "spacing":
                require(current["exchange"] == old["exchange"], name)
                for new, previous in zip(current["result"]["rows"], old["result"]["rows"], strict=True):
                    require(new["min_area_mm2"] > 0 and
                            dict(new, min_area_mm2=previous["min_area_mm2"]) == previous, name)
    stable(manifest.parent/"after.json", load(manifest.parent/"spacing.json")["rows"], 192)
    accuracy(PREVIOUS, ("sweep", "after"))
    accuracy(manifest.parent, ("after",))


def static(path, seed=None, before=False):
    report = load(path)
    require(report.get("seed") == seed, path)
    rows = report["rows"]
    refused, areas = [], []
    for r, case in zip(rows, placements(True, seed) if seed else cases(), strict=True):
        require(matches(r, case), case)
        step, data = r["step"], r["result"]
        require(r["step_ok"] and step["ok"] and step["valid"] and step["inner_loops"] == [3, 3]
                and step["volume_rel"] < 1e-6 and step["center_mm"] < 1e-5, case)
        require(data["loops"] == 2 and data["stations"] == 0, case)
        success = True
        for n, q in zip((24, 48), data["rows"], strict=True):
            require(n == q["segments"] and q["paired"] and q["same_buffers"]
                    and q["shared"] == 3*384+4*n and q["min_area_mm2"] > 0 and q["disagree"] == 0, case)
            areas.append(q["min_area_mm2"])
            if "capture_error" in q:
                require(before and REFUSAL in q["capture_error"], case)
                refused.append((r.get("id", r.get("station")), n))
                success = False
            else:
                require(q["seeding"]["probes"] == q["seeding"]["fallback"] == 0, case)
        require(r["ok"] == r["native_ok"] == success, case)
    require(len(refused) == ((8 if seed else 20) if before else 0), path)
    print(path, len(rows), "STEP solids, refused", refused, "min area", min(areas),
          "worst STEP relative volume and centroid mm", max(r["step"]["volume_rel"] for r in rows),
          max(r["step"]["center_mm"] for r in rows))


def anchors(path):
    rows = load(path)["rows"]
    for r, case in zip(rows, bisectors(), strict=True):
        require(matches(r, case) and r["ok"] and r["same_layout"] and r["changed"] == 0, case)
        for group in ("fresh", "rounded"):
            require(len(r[group]) == 2 and all(valid(q) for q in r[group]), case)
        for key in ("forward", "reverse"):
            q = r[key]
            require(q["ok"] and q["same_signature"] and q["same_indices"] and valid(q["mesh"])
                    and max(q["position_mm"], q["normal"]) < 1e-7, case)
    print(path, len(rows), "stable bisectors")


def staggered_cost(d):
    expected = list(placements())[7::8]
    for n in (24, 48):
        report = load(d/f"staggered-{n}.json")
        require(report["staggered"] and report["segments"] == n and report["stage"] == "capture", n)
        require(len(report["rows"]) == 24 and report["baseline"]["inputs"] == report["current"]["inputs"], n)
        for label, folder in (("baseline", d/"initial"), ("current", d)):
            require(report[label]["sha256"] == load(folder/"motion.json")["sha256"], n)
        for axis, case in enumerate(expected):
            require(report["current"]["inputs"][axis]["x"] == case["x"], n)
            rows = [r for r in report["rows"] if r["axis"] == axis]
            require([r["batch"] for r in rows] == list(range(12)), axis)
            for r in rows:
                require(all(len(q["warm"]) == 5 and min(q["warm"]) > 0 for q in r["ms"].values()), axis)
            a, b = [[median(r["ms"][k]["warm"]) for r in rows] for k in ("baseline", "current")]
            ratios = [v/u for u, v in zip(a, b, strict=True)]
            print(n, axis, "staggered ms", median(a), median(b), "ratios", median(ratios), min(ratios), max(ratios))


def arrays(path):
    from probe_bore_arrays import cases as array_cases, reference
    rows = load(path)["rows"]
    for r, case in zip(rows, array_cases(), strict=True):
        require(matches(r, case), case)
        require(r["expected_mm3"] == reference(case["x"])[0], case)
        if len(r["order"]) == 3:
            step = r["step"]
            require(r["ok"] and step["valid"] and step["wires"] == [3, 3]
                    and step["volume_rel"] < 1e-6 and step["center_mm"] < 1e-5, case)
            for n in ("24", "48"):
                q = r[n]
                require(q["ok"] and valid(q) and q["volume_rel"] < .01
                        and q["seeding"]["local_probe_steps"] == q["seeding"]["full_fallback_params"] == 0, case)
        else:
            require(not r["ok"], case)
            for k in ("step", "24", "48"):
                require(not r[k]["ok"] and "node 12 boolean Difference" in r[k]["error"]
                        and "uncertified surface-surface intersection" in r[k]["error"], case)
    print(path, "2 three-hole passes and 8 longer histories refused at the fourth tool")


def identities(d):
    # The harness and its imported extension can be different revisions.
    # Check the build actually used in each cohort, even on a fresh rerun.
    for folder, prefix in ((d, ""), (d/"initial", ""), (d, "before")):
        reports = [load(folder/name) for name in (
            ("before.json", "reserved-before.json", "motion-before.json", "reserved-motion-before.json")
            if prefix else ("static.json", "reserved.json", "motion.json", "reserved-motion.json", "anchors.json"))]
        if folder == d and not prefix:
            reports.extend(load(d/name) for name in ("confirmation.json", "confirmation-motion.json"))
        if folder != d:
            reports.append(load(folder/"switches.json"))
        if not prefix:
            reports.append(load(folder/"guard.json"))
        require(len({r["sha256"] for r in reports}) == 1, folder)
        require(len({r["binary_hash"] for r in reports if "binary_hash" in r}) == 1, folder)


def check(d):
    identities(d)
    initial = d/"initial"
    for folder in (initial, d):
        anchors(folder/"anchors.json")
        static(folder/"static.json")
        static(folder/"reserved.json", SEED)
        roof_motion(folder/"motion.json", available=32)
    static(d/"before.json", before=True)
    static(d/"reserved-before.json", SEED, before=True)
    static(d/"confirmation.json", CONFIRMATION)
    roof_motion(d/"motion-before.json")
    roof_motion(d/"reserved-motion-before.json", seed=SEED, available=24, switch=(7, 24))
    source = initial/"reserved-motion.json"
    roof_motion(source, seed=SEED, available=32, switch=(7, 24))
    diag = load(initial/"switches.json")
    require(diag["source_sha256"] == hashlib.sha256(source.read_bytes()).hexdigest(), source)
    for r, i in zip(diag["rows"], [7], strict=True):
        require(r["id"] == i and r["segments"] == 24, i)
        for e, param in zip(r["changes"], (11, 13), strict=True):
            require(e["parameter"] == param and e["step_mm"] == 5e-6 and not e["same_layout"]
                    and e["same_signature"] and e["position_mm"] < 1e-7, param)
            for side in ("removed", "added"):
                require(len(e[side]) == (2 if param == 11 else 4) and all(min(q["z_mm"]) > 8 and q["min_cos"] > 0
                        and q["rounded_min_cos"] > 0 for q in e[side]), param)
    guard(initial/"guard.json", source, baseline=True)
    guard(d/"guard.json", source)
    roof_motion(d/"reserved-motion.json", seed=SEED, available=32)
    roof_motion(d/"confirmation-motion.json", seed=CONFIRMATION, available=32)
    samples = ("motion", "reserved-motion", "confirmation-motion")
    for sample in samples:
        new = d/(sample+".json")
        edits = [e for r in load(new)["rows"] for e in r["edits"]]
        print(new, "max replay discrepancy", {k: max(e["replay"][k] for e in edits)
                                               for k in ("position_mm", "normal")})
    accuracy(initial, ("motion", "reserved-motion"))
    accuracy(d, samples)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    parser.add_argument("--record-controls", type=Path, help="compact fresh raw controls into a new manifest")
    parser.add_argument("--roofs-only", action="store_true")
    args = parser.parse_args()
    check(args.directory)
    if not args.roofs_only:
        controls(args.directory/"controls.json", args.record_controls)
        timings(args.directory)
        staggered_cost(args.directory)
        arrays(args.directory/"arrays.json")

"""Check all guarded decisions against fixed endpoints, mesh gates and control runs."""

import argparse
from collections import Counter
from itertools import product
import hashlib
import json
from pathlib import Path
from statistics import median

from check_bore_study import require
from check_joined_caps import guards
from probe_joined_guard_pose import cases, verify, ANGLES
from probe_joined_precision import cases as precision_cases
from validate_joined_motion import PARAMS, steps
from time_joined_replay import inputs
from validate_joined_replay import archived, load, passed, reference, SOURCES


def controls(folder, binary, rerun, write):
    guards(folder, rerun, write)
    old = folder.parent/"joined-caps"
    manifest = {} if write else load(folder, "controls")
    for name in ("static", "static-confirm", "motion", "motion-confirm"):
        def extract(data):
            times = []
            for row in data["rows"]:
                if "native" in row:
                    for key in ("us", "study_us", "step_us"):
                        if key in row["native"]:
                            times.append(row["native"].pop(key))
            return times

        prior = load(old, name)
        count = len(extract(prior))
        if rerun:
            data = load(rerun, name)
            times = extract(data)
            require(data["rows"] == prior["rows"] and data["sha256"] == binary, name)
        digest = hashlib.sha256(json.dumps(prior["rows"], sort_keys=True).encode()).hexdigest()
        if write:
            manifest[name] = dict(header={k: v for k, v in data.items() if k != "rows"},
                                  sha256=digest, times_us=times)
        item = manifest[name]
        require(item["sha256"] == digest and item["header"]["sha256"] == binary
                and len(item["times_us"]) == count and all(t > 0 for t in item["times_us"]), name)
        print("Control rows", name, len(prior["rows"]))
    if write:
        (folder/"controls.json").write_text(json.dumps(manifest, indent=2)+"\n")


def replay(folder, name, binary):
    data = load(folder, name)
    require(data["sha256"] == binary, name)
    rows = list(archived(folder.parent/"joined-caps", name))
    for n in ("24", "48"):
        counts = Counter()
        cosines, volumes, ratios = [], [], []
        for row, (expected, trials) in zip(data["rows"], rows, strict=True):
            require(all(row[k] == v for k, v in expected.items()) and row["ok"], expected)
            result = row["result"][n]
            require(result["capture_us"] > 0, expected)
            for i, (q, (x, changed, safe)) in enumerate(zip(result["edits"], trials, strict=True)):
                volume = reference(row["scope"], x, row["shift"])["mm3"]
                require(passed(q, safe, changed, volume), (expected, i, n, q))
                if i == len(trials)-1:
                    counts["base"] += 1
                elif i >= 24:
                    counts["rotated" if safe else "refused"] += 1
                else:
                    ratios.append(q["us"]/q["fresh_us"])
                    counts["switch" if changed else "steady"] += 1
                if safe:
                    cosines.append(q["cos"])
                    volumes.append(abs(q["stats"]["volume"]/volume-1))
        if name == "phase":
            require(counts == dict(base=56, rotated=230, refused=122, switch=104, steady=1240), counts)
        else:
            size = 112 if name == "fresh" else 64
            require(counts == dict(base=size, steady=24*size), counts)
        print(name, n, counts, "min cosine", min(cosines), "max volume error", max(volumes),
              "median trial ratio", median(ratios))


def posed(folder, binary):
    data = load(folder, "pose")
    require(data["sha256"] == binary, "pose binary")
    for r, case in zip(data["rows"], cases(), strict=True):
        require(all(r[k] == v for k, v in case.items()) and r["ok"] and verify(r), case)
    for n in ("24", "48"):
        edits = [q for r in data["rows"] for q in r["result"][n]["edits"][:-1]]
        counts = Counter((abs(d), "error" in q) for d, q in zip(ANGLES*8, edits, strict=True))
        print("Oblique rotation", n, counts, "accepted", sum("error" not in q for q in edits),
              "max area delta", max(q["delta_mm2"] for q in edits))


def precision(folder, binary):
    data = load(folder, "precision")
    require(data["sha256"] == binary, "precision binary")
    probes, base = [], []
    for row, case in zip(data["rows"], (r for r in precision_cases() if r["gap"] < 0), strict=True):
        require(all(row[k] == v for k, v in case.items()), case)
        base.append(row["base_error"])
        for q, (i, h) in zip(row["probes"], product(PARAMS, steps(abs(case["gap"]))), strict=True):
            require((q["parameter"], q["h"]) == (i, h) and min(q["rounding"]) >= 0, case)
            probes.append(q["rounding"])
        require(row["ok"] == all(max(q["rounding"]) < 1e-6 for q in row["probes"]), case)
    require(len(probes) == 2112, "precision trial count")
    for key, records in (("base", base), ("slope", probes)):
        for col in zip(*records, strict=True):
            print("Rounding", key, "median", median(col), "max", max(col),
                  "misses", sum(q >= 1e-6 for q in col), "of", len(col))


def timing(folder, binary):
    data = load(folder, "time")
    require(data["sha256"] == binary and len(data["rows"]) == 8, "timing binary")
    phase = {r["id"]: [] for r in inputs()}
    for r in load(folder, "phase")["rows"]:
        if r["angle"] == 1.875:
            phase[r["id"]].append(r)
    print("Peak KiB", [r["peak_kib"] for r in data["rows"]])
    for n in ("24", "48"):
        pairs = []
        for r, case in zip(data["rows"], inputs(), strict=True):
            require(all(r[k] == v for k, v in case.items()) and len(r["blocks"]) == 8
                    and r["peak_kib"] > 0, case)
            ref = phase[r["id"]][int(r["reverse"])]["result"][n]["edits"]
            times = []
            for i, block in enumerate(r["blocks"]):
                require(block[n]["capture_us"] > 0, case)
                for j, (q, expected) in enumerate(zip(block[n]["edits"], [ref[0], ref[0], ref[-1]], strict=True)):
                    require(q["us"] > 0 and q["fresh_us"] > 0 and all(q[k] == v for k, v in expected.items()
                            if k not in ("us", "fresh_us")), (case, i, j))
                    if i >= 2 and j < 2:
                        times.append(q)
            a, b = (median(q[k] for q in times) for k in ("fresh_us", "us"))
            capture = median(z[n]["capture_us"] for z in r["blocks"][2:])
            pairs.append([capture, a, b, b/a])
            print(n, r["scope"], r["reverse"], "capture fresh replay ratio", pairs[-1])
        print(n, "medians", [median(x) for x in zip(*pairs)], "worst ratio", max(x[-1] for x in pairs))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--rerun", type=Path)
    parser.add_argument("--write-controls", action="store_true")
    args = parser.parse_args()
    if args.write_controls and not args.rerun:
        parser.error("--write-controls requires --rerun")
    binary = load(args.folder, "phase")["sha256"]
    for source in SOURCES:
        replay(args.folder, source, binary)
    posed(args.folder, binary)
    precision(args.folder, binary)
    controls(args.folder, binary, args.rerun, args.write_controls)
    timing(args.folder, binary)

"""Check the two base candidates against the divider and well-spaced array studies."""

import argparse
import hashlib
from pathlib import Path
from statistics import median

from check_array_dividers import controls, geometry, load, motion
import check_bore_arrays as spaced
from check_bore_study import require
from validate_array_dividers import CONFIRMATION, SEED, VERIFICATION

SETS = (("", SEED), ("reserved", SEED), ("confirmation", CONFIRMATION), ("verification", VERIFICATION))


def endpoints(folder, name, source, *, failed=False):
    data = load(folder/(name+".json"))
    require(data["source_sha256"] == hashlib.sha256(source.read_bytes()).hexdigest(), name)
    changes = set()
    reversed_faces = 0
    rows = (row for row in load(source)["rows"] if not row["ok"])
    for row, expected in zip(data["rows"], rows, strict=True):
        key = row["id"], row["segments"]
        require(key == (expected["id"], expected["segments"]) and row["ok"] != failed, key)
        require(row["base"]["nonpositive"] == 0 and row["base"]["rounded_min_projected_mm2"] > 0, key)
        edits = ((q["parameter"], e["sign"]*q["h"]) for q in expected["probes"] for e in q["ends"] if not e["ok"])
        for e, edit in zip(row["edits"], edits, strict=True):
            require((e["parameter"], e["delta"]) == edit and e["same_layout"] != failed, (key, edit))
            changes.add((*key, *edit))
            if failed:
                slots = 2 if row["id"] == 9 else 1
                require(len(e["slots"]) == len(e["edited"]) == len(e["original"]) == slots, key)
                if row["id"] == 11:
                    a, b, c = e["original"][0]
                    require(e["edited"][0] in ([b, c, a], [c, a, b]), key)
                else:
                    require({tuple(sorted(t)) for t in e["original"]} !=
                            {tuple(sorted(t)) for t in e["edited"]}, key)
            else:
                require(e["slots"] == e["edited"] == e["original"] == [], key)
            bad = failed and row["id"] == 9 and e["parameter"] == 7
            require(e["nonpositive"] == int(bad) and (e["rounded_min_projected_mm2"] > 0) != bad, (key, edit))
            reversed_faces += e["nonpositive"]
    print(name, len(changes), "signed edits,", reversed_faces, "reversed triangles")
    return changes


def builds(folder):
    suite = load(folder/"suites.json")
    previous = suite["previous"]["sha256"]
    current = suite["sha256"]
    for path in folder.rglob("*.json"):
        if path.stem in ("suites", "alternating"):
            continue
        initial = path.parent.name == "initial" or path.stem == "chord"
        baseline = path.stem in ("before", "cost-before")
        source = suite["previous"] if baseline else suite["initial"] if initial else suite
        data = load(path)
        require(data["sha256"] == source["sha256"], path)
        if "native_sha256" in data:
            require(data["native_sha256"] == source["native_sha256"], path)
        if "mode" in data:
            require(data["revision"] == source["revision"], path)
    for name in ("cost-before", "cost"):
        data = load(folder/(name+".json"))
        require(data["stock"]["gap"] == .00002 and data["peak_rss_kib"] > 0, name)
        for row, n in zip(data["samples"], (24, 48), strict=True):
            require(row["segments"] == n and data["stock"]["x"] == row["x"], name)
            for timings in row["ms"].values():
                require(timings["first"] > 0 and len(timings["warm"]) == 5 and min(timings["warm"]) > 0, name)
            print(name, n, {k: round(median(v["warm"]), 4) for k, v in row["ms"].items()})
    positions, samples = {}, {}
    for run, old in zip(load(folder/"alternating.json"), (True, False, False, True, False, True, True, False),
                        strict=True):
        require(run["old"] == old and run["sha256"] == (previous if old else current), "timing build")
        for row, (n, segments) in zip(run["rows"], ((9, 24), (12, 48)), strict=True):
            require(len(row["order"]) == n and row["segments"] == segments and len(row["ms"]) == 8, n)
            key = row["x"], row["order"], row["positions_sha256"]
            require(positions.setdefault(n, key) == key, n)
            for field in ("capture", "replay"):
                values = [q[field] for q in row["ms"][1:]]
                require(min(values) > 0., field)
                samples.setdefault((n, field, old), []).extend(values)
    for n in (9, 12):
        for field in ("capture", "replay"):
            a, b = (median(samples[n, field, old]) for old in (True, False))
            print(n, field, round(a, 3), round(b, 3), "ms, change", round(100*(b/a-1), 2), "%")
    require(suite["rust"]["failed"] == 0 and suite["rust"]["passed"] >= 1157, "Rust")
    require(int(suite["python"]["summary"].split()[0]) >= 270, "Python")
    print(suite["rust"], suite["python"]["summary"])



def check(folder, static_only):
    initial = folder/"initial"
    source = initial/"motion-confirmation.json"
    misses = endpoints(folder, "before", source, failed=True)
    require(len(misses) == 10 and misses == endpoints(folder, "chord", source, failed=True), "confirmation")
    require(misses == endpoints(folder, "after", source), "fixed")
    require(len(endpoints(folder, "original", folder.parent/"array-dividers/motion-reserved.json")) == 32,
            "original regressions")
    for d in (initial, folder):
        for name, seed in SETS:
            if name == "verification" and d == initial:
                continue
            suffix = "-"+name if name else ""
            geometry(d, "static"+suffix, bool(name), seed=seed)
            controls(d, suffix, bool(name), seed=seed)
            if not static_only:
                failures = misses if d == initial and name == "confirmation" else ()
                motion(d, bool(name), failures, label=name, seed=seed, rounded=d != initial)
    if not static_only:
        builds(folder)
        for suffix in ("", "-reserved"):
            spaced.native(folder/"spaced", suffix)
            spaced.static(folder/"spaced", suffix)
            spaced.motion(folder/"spaced", suffix)
        controls_after = load(folder/"spaced/controls.json")["rows"]
        require(controls_after == load(folder.parent/"array-spacing/arrays/controls.json")["rows"],
                "well-spaced controls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--static-only", action="store_true")
    args = parser.parse_args()
    check(args.folder, args.static_only)

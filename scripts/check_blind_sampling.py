"""Recompute the local blind-cut sampling gates from fresh or archived observations."""
import argparse
from collections import Counter
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import median

from check_bore_study import require
from check_floor_motion import sampling, size_rows
from check_separated_motion import read
from check_shallow_motion import alignment, alignment_rows
from probe_blind_sampling import cases, passed, slope, target, valid
from probe_shallow_alignment import boundaries
from time_blind_sampling import inputs


def pairs(data, group, *, fixed=True, expected=()):
    require(data["fixed"] == fixed and data["group"] == group, group)
    failed = []
    for i, (s, row) in enumerate(zip(cases(group), data["rows"], strict=True)):
        key = group, i
        require(row["spec"] == s and "error" not in row, key)
        k, h = s["parameter"], s["h"]
        for side, end in zip((-1, 1), row["ends"], strict=True):
            x = s["x"].copy()
            x[k] += side*h
            require(end["side"] == side and end["ref"] == target(x) and valid(end["mesh"]), key)
            if fixed and i not in expected:
                require(abs(end["rate"]/slope(x, k)-1.) < .01, (key, side, "autograd"))
        a, b = row["ends"]
        delta = b["mesh"]["signed_mm3"]-a["mesh"]["signed_mm3"]
        require(row["delta"] == delta and row["central"] == delta/(2.*h), key)
        require(row["ok"] == passed(row), key)
        if not fixed or (group == "lateral" and i in expected):
            require(not any(row[q] for q in ("layout", "signature", "connectivity")), key)
            require(len(row["replay"]) == 2 and all(
                q[route] == "TopologyChangedError" for q in row["replay"]
                for route in ("position", "normal")), key)
        if not row["ok"]:
            failed.append(i)
    require(failed == list(expected), (group, failed))
    for axis in (8, 2):
        rows = [r for r in data["rows"] if r["spec"]["parameter"] == axis]
        if not rows:
            continue
        errors = [abs(r["central"]/r["slope"]-1.) for r in rows]
        print(group, axis, sum(r["ok"] for r in rows), "/", len(rows),
              "peak jump", max(abs(r["delta"]) for r in rows), "relative median/max", median(errors), max(errors))
    if fixed:
        results = [q for r in data["rows"] for q in r["replay"] if q.get("valid")]
        print("measured replays", len(results), "max", [max(q[k] for q in results) for k in ("position", "normal")])


def retained(grid, aligned, fixed):
    require(all(r["ok"] and r.get("fixed", False) == fixed for r in grid["sizes"]), "size sweep")
    require(all(r.get("fixed", False) == fixed for r in aligned["rows"]), "alignment policy")
    if not fixed:
        size_rows(grid, original=True)
        alignment(aligned, False)
        require(grid["switches"] == [
            {k: v for k, v in row.items() if k not in ("h", "parameter")}
            for row in aligned["boundaries"] if row["h"] == 1e-6 and row["parameter"] == 8
        ], "adaptive depth cases")
        return
    sampling(grid, original=True)
    alignment_rows(aligned, False)
    for spec, row in zip(boundaries(), aligned["boundaries"], strict=True):
        require(spec.items() <= row.items() and row["fixed"] and row["layout"] and row["signature"], spec)
        for side, end, q in zip((-1, 1), row["ends"], row["replay"], strict=True):
            require(side == end["side"] and end["valid"] and valid(end["mesh"]), spec)
            require(abs(end["floor_rate"]/(-math.pi*2.25)-1.) < .01, spec)
            require(q["valid"] and q["positions"]["size"] == end["vertices"]*24
                    and q["normals"]["size"] > 0, spec)


def timing(data, fixed):
    require(data["cases"] == list(inputs()) and data["fixed"] == fixed, "timing cases")
    rows = data["rows"]
    require(len(data["first"]) == 4 and data["peak_rss_kib"] > 0, "timing warmup")
    require(sorted((r["case"], r["repeat"]) for r in rows) ==
            [(i, j) for i in range(4) for j in range(5)], "timing repeats")
    for label in ("shallow", "ordinary"):
        samples = [r for r in rows if data["cases"][r["case"]]["label"] == label]
        print(label, "vertices", sorted({r["vertices"] for r in samples}), "rss", data["peak_rss_kib"])
        for k in ("forward_ms", "reverse_ms", "step_ms"):
            ms = [r[k] for r in samples]
            require(all(0 < x < math.inf for x in ms), k)
            print(k, median(ms), max(ms))


def check(folder):
    manifest = folder/"manifest.json"
    if manifest.exists():
        info = json.loads(manifest.read_text())
        for name, digest in info["files"].items():
            require(sha256((folder/name).read_bytes()).hexdigest() == digest, name)
    old, new = [read(folder, k)["extension"] for k in ("old-grid", "g5")]
    require(old != new, "extension hashes")
    if manifest.exists():
        require((old, new) == (info["baseline_extension"], info["extension"]), "manifest builds")

    def load(k, digest=new):
        record = read(folder, k)
        require(record["extension"] == digest, k)
        return record

    for prefix, time, build in (("old-", "old-time", old), ("adaptive-", "current-time", new)):
        retained(load(prefix+"grid", build), load(prefix+"alignment", build), False)
        timing(load(time, build), False)
    for suffix, groups in (("grid", ("sizes", "switches")), ("alignment", ("rows", "boundaries"))):
        before, after = load("old-"+suffix, old), load("adaptive-"+suffix)
        for group in groups:
            for first, current in zip(before[group], after[group], strict=True):
                require({k: v for k, v in first.items() if k != "fixed"} ==
                        {k: v for k, v in current.items() if k != "fixed"}, ("adaptive drift", group))
    pairs(load("adaptive"), "original", fixed=False, expected=range(48))
    retained(load("g5"), load("a5"), True)
    timing(load("fixed-time"), True)
    for group in ("original", "steps", "neighbors", "reserved"):
        pairs(load("trial5" if group == "original" else group+"5"), group)
    pairs(load("lateral5"), "lateral", expected=(10,))
    pairs(load("smaller5"), "smaller")
    # Retain the unsuccessful candidates including the first use of the reserved sample.
    for i, misses in enumerate((range(32, 44), range(36, 40), (), ()), 1):
        pairs(read(folder, f"trial{i}"), "original", expected=misses)
    trial = read(folder, "trial3")["extension"]
    pairs(load("steps", trial), "steps", expected=(83, 87, 91, 95))
    for group in ("neighbors", "reserved"):
        pairs(load(group, trial), group)
    broken = load("g3", trial)["sizes"]
    require(len(broken) == 96 and Counter(r["mesh"]["closed"] for r in broken if not r["ok"])
            == {False: 20, True: 1}, "short wall")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)

"""Recompute helix safety gates and retain the motion and slope failures."""

import argparse
from itertools import product
import math
from pathlib import Path
from statistics import median

from check_bore_study import require
from check_separated_motion import read
from probe_helix_clearance import cases, reserved, witness
from probe_helix_motion import analytical, expected, NAMES, valid


def solids(folder, label, inputs):
    accepted = []
    errors = []
    rows = read(folder, label)["rows"]
    for spec, row in zip(inputs, rows, strict=True):
        require(row["spec"] == list(spec), spec)
        w = row["witness"]
        require(abs(w["clearance"]-witness(*spec)["clearance"]) < 1e-8 and w["residual"] < 1e-9, spec)
        step = row["step"]
        if w["clearance"] < 0:
            for q in (step, row["capture"]):
                require(set(q) == {"refusal"} and "sections intersect" in q["refusal"], spec)
            continue
        accepted.append(spec)
        require(row["capture"]["volume"] > 0 and step["valid"] and step["solids"] == 1, spec)
        require(step["self_check"] == dict(error=False, faulty=False, reports=[]), spec)
        error = abs(step["volume"]/expected((*spec, 6.))[0]-1.)
        require(error < 1e-6, spec)
        errors.append(error)
    print(label, len(accepted), "accepted", len(rows)-len(accepted), "refused", max(errors), "STEP error")
    return accepted


def motion(folder, clear, label="planes"):
    rows = read(folder, label)["rows"]
    if label == "planes":
        require(rows == read(folder, "oldplanes")["rows"], "control change")
    edits = switches = checks = comparable = 0
    failures = dict.fromkeys(NAMES, 0)
    maxima = {}
    for spec, row in zip(clear, rows, strict=True):
        require(row["x"] == [*spec, 6.], spec)
        require(analytical(row["seeding"]) and valid(row["mesh"]), spec)
        vol, rates = expected(row["x"])
        require(vol == row["target"] and rates == row["expected"], spec)
        err = abs(row["volume"]/vol-1.)
        require(err < .01, spec)
        slopes = []
        for k, rate, ref in zip(NAMES, row["rates"], rates, strict=True):
            delta = abs(rate/ref-1.) if ref else abs(rate)
            failures[k] += delta >= .01
            slopes.append(delta)
        print(spec, "volume", err, "slope errors", slopes)
        for q, key in zip(row["probes"], product((*NAMES, "mixed"), (1e-5, 5e-6)), strict=True):
            require((q["name"], q["step"]) == key, key)
            for e, sign in zip(q["ends"], (1, -1), strict=True):
                require(e["sign"] == sign and e["fresh"] and e["replay"] and e["signature"], key)
                require(e["position"] == e["normal"] == 0., key)
                edits += 1
                if not e["layout"]:
                    switches += 1
                    require(sum(e["caps"]) == sum(e["new_caps"]) == e["changed"] > 0, key)
            same = all(e["layout"] for e in q["ends"])
            require(q["ok"] == same and len(q["errors"]) == (7 if same else 4), key)
            for k, value in q["errors"].items():
                require(value < 1e-6, key)
                maxima[k] = max(maxima.get(k, 0.), value)
            comparable += same
            checks += 1
    print("changed layouts", switches, "/", edits, "comparable pairs", comparable, "/", checks)
    print("maxima", maxima, "slope misses", failures)
    return edits, switches, checks, comparable, failures


def timings(folder, clear):
    for label in ("old-time", "time"):
        data = read(folder, label)
        groups = {False: [], True: []}
        for spec, q in zip(cases(), data["rows"], strict=True):
            require(q["spec"] == list(spec) and len(q["repeats"]) == 5, spec)
            groups[spec in clear].extend(q["repeats"])
        print(label, "peak KiB", data["peak_rss_kib"])
        for accepted, records in groups.items():
            fields = ("forward_ms", "reverse_ms", "build_ms", "capture_ms") if accepted or label == "old-time" else ("refusal_ms",)
            print("clear", accepted, len(records), {k: median(q[k] for q in records) for k in fields})


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    folder = parser.parse_args().folder
    clear = solids(folder, "original", cases())
    require(len(clear) == 4 and len(solids(folder, "reserved", reserved())) == 6, "controls")
    motion(folder, clear)
    timings(folder, clear)
    require(read(folder, "control")["operations"]["SweepHelix"]["ok"], "historical survey")

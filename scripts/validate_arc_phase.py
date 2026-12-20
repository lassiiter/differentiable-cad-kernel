"""Replay the Round 99 motion comparison, including the remaining failures."""
import argparse
from itertools import product
import math
from pathlib import Path

from validate_arc_seeding import geometry, pairs
from validate_slot_incidence import check_time, motion, read, require, slots, specs


def half_disks(folder):
    failures = []
    data = read(folder, "dshape")["rows"]
    cases = product(((False, 5.), (False, -5.), (True, 12.)), (39., 90., 123.))
    for ((cut, depth), split), row in zip(cases, data, strict=True):
        require((cut, depth, split) == (row["cut"], row["depth"], row["split"]), row)
        area = math.pi*1.7**2/2.
        target = 10.*(120.-area) if cut else abs(depth)*area
        ref = row["reference"]
        require(ref["valid"] and ref["solids"] == 1 and abs(ref["volume"]/target-1.) < 1e-10, row)
        require(slots.valid(row["mesh"]) and abs(row["mesh"]["signed_mm3"]/target-1.) < .01, row)
        for mode in ("direct", "retained"):
            item = row[mode]
            require(item["valid"] and item["solids"] == 1, row)
            vol = item["volume"]-target
            distance = math.dist(item["centroid"], ref["centroid"])
            if abs(vol/target) >= 1e-6 or distance >= 1e-5:
                require(cut, row)
                failures.append((split, mode, vol, distance))
    print(folder.name, "half-disk STEP accuracy failures of 18", failures)
    return failures


def tilted(folder):
    rows = read(folder, "tilt")["rows"]
    cases = product((32., 87., 141.), (-1, 1), (False, True), (False, True))
    errors = []
    for spec, row in zip(cases, rows, strict=True):
        require(tuple(row["spec"]) == spec, row)
        require(not row["seeds"]["local_probe_steps"] and not row["seeds"]["full_fallback_params"], row)
        require(max(row["frozen"]) < 1e-6 and len(row["adjoint"]) == len(row["frozen"]) == 2, row)
        errors.append(max(row["velocity"], *row["adjoint"]))
    hits = sum(e < 1e-6 for e in errors)
    print(folder.name, "tilted tests passing", hits, "worst error", max(errors))
    require(hits == (24 if folder.name == "after" else 0), folder)


def check(root, timing):
    baseline = root/"before"
    for phase in ("before", "first", "after"):
        folder = root/phase
        if phase != "first":
            tilted(folder)
            require(len(half_disks(folder)) == 6, phase)
        geometry(folder)
        for group in ("local", "sweep", "near", "micro"):
            require(motion(folder, group) == (0, 4 if group == "micro" else 0), group)
            for a, b in zip(read(baseline, group)["rows"], read(folder, group)["rows"], strict=True):
                require(("error" in a) == ("error" in b), a["spec"])
        for group in ("slot", "edited", "edits", "smotion", "pose"):
            old, new = [read(f, group)["rows"] for f in (baseline, folder)]
            if group in ("slot", "edited"):
                reference = slots.cases() if group == "slot" else specs("edited")
                require([r["spec"] for r in new] == list(reference), group)
            failed, recovered = [], []
            for i, (a, b) in enumerate(zip(old, new, strict=True)):
                seeds = b["seeding"] if "seeding" in b else b["seeds"]
                require(not seeds["local_probe_steps"] and not seeds["full_fallback_params"], i)
                require(a["mesh"] == b["mesh"] and slots.valid(b["mesh"]) and a["spec"] == b["spec"], i)
                if "direct" in b:
                    require(a["direct"] == b["direct"] and a["retained"] == b["retained"], i)
                require(math.dist(a["rates"][:2], b["rates"][:2]) < 1e-8, i)
                if group == "pose":
                    require(a["angular_volume"] == b["angular_volume"] and abs(b["rates"][3]) < 1e-7, i)
                    if abs(b["rates"][2]) >= 1e-7:
                        plus, minus = b["angular_volume"]
                        require(plus["layout"] and minus["layout"], i)
                        fresh, frozen = [(plus[k]-minus[k])/2e-5 for k in ("fresh", "frozen")]
                        print(phase, i, "angular volume rates", b["rates"][2], fresh, frozen)
                        if phase != "before":
                            require(max(abs(b["rates"][2]-r) for r in (fresh, frozen)) < 1e-6, i)
                for u, v in zip(a.get("probes", []), b.get("probes", []), strict=True):
                    require(u["ends"] == v["ends"] and (not u["ok"] or v["ok"]), i)
                    if max(v["errors"].values()) >= 1e-6:
                        require(max(u["errors"].values()) >= 1e-6, i)
                        failed.append(i)
                    if v["ok"] and not u["ok"]:
                        recovered.append((i, v["name"], v["step"]))
            if group in ("smotion", "pose"):
                pairs(folder, group)
                print(phase, group, len(failed), "error failures in", sorted(set(failed)), "new passes", recovered)
                if group == "pose":
                    require((len(failed), len(recovered)) == ((36, 0) if phase == "before" else (12, 10)), phase)
        if timing and phase != "first":
            check_time(folder)
            check_time(root/"repeat"/phase)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("--skip-time", action="store_true")
    args = parser.parse_args()
    check(args.root, not args.skip_time)

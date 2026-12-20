"""Recompute the rounded cap, material derivative and recapture gates."""
import argparse
from collections import Counter
from itertools import product
import math
from pathlib import Path

from check_bore_study import require
import check_corner_trims as corners
import check_plate_finishes as mixed
import probe_arc_finish as finish
from check_separated_motion import read
from probe_arc_replay import inputs
from probe_corner_contact import cases, chords
from validate_arc_clearance import (
    MIX, NAMES, NOMINAL, good, offsets, plate, specs, steps, target,
)


def screen(folder, group, reserved=False):
    def programs(held):
        return offsets() if group == "offset" else specs(held)
    mixed.cohort(folder/group, reserved, cases=programs, edits=NOMINAL, names=NAMES,
                 mix=MIX, target=target, order_key=None, steps=steps)
    rows = read(folder/group, "reserved" if reserved else "geometry")["rows"]
    for s, r in zip(programs(reserved), rows, strict=True):
        require(s == r["spec"] and good(r), s)
    print(group, "minimum triangle area", min(r["edits"][0]["mesh"]["min_area_mm2"] for r in rows))


def physical(folder, index):
    for name, samples in (("chord", chords()), ("contact", cases())):
        stats = Counter()
        for s, r in zip(samples, read(folder, name+str(index))["rows"], strict=True):
            require(s == r["spec"], s)
            crossing = not s["arc"] and s["gap"] <= -.01
            if s["gap"] <= 0. and not crossing:
                require("open boundary" in r["error"] == r["direct_error"] and "mesh" not in r, s)
                stats["explicit"] += 1
                continue
            a, b = r["direct"], r["reference"]
            require(a["valid"] and b["valid"] and a["solids"] == b["solids"] == 1
                    and a["error"] < 1e-8 and math.dist(a["centroid"], b["centroid"]) < 1e-7
                    and plate.valid(r["mesh"]), s)
            if crossing:
                require("plate_moments requires" in r["error"], s)
            else:
                require(a["kinds"] == b["kinds"] == {"PLANE": 6, "CYLINDER": 5} and b["error"] < 1e-8, s)
                corners.paired.check_mass(dict(native=r["mass"], reference=b))
            stats["crossing" if crossing else "clear"] += 1
        print(name, dict(stats))


def replay(folder, index):
    stats = Counter()
    for (s, end), r in zip(inputs(), read(folder, "replay"+str(index))["rows"], strict=True):
        require(s == r["spec"] and r["end"] == end, s)
        require(plate.valid(r["base"]) and plate.valid(r["fresh"]), s)
        if r["layout"]:
            require(plate.valid(r["replay"]) and max(r["position"], r["normal"]) < 1e-7, s)
            stats["same"] += 1
        elif index == 4:
            stats["changed valid" if plate.valid(r["replay"]) else "changed invalid"] += 1
        else:
            require("plate corner subdivision changed" in r["refused"] and "replay" not in r, s)
            stats["recapture"] += 1
    if index == 4:
        require(stats == {"same": 19, "changed valid": 14, "changed invalid": 15}, stats)
    else:
        require(stats["same"] and stats["recapture"], stats)
    print("replay", index, dict(stats))


def finishes(folder):
    rows = read(folder, "finish8")["rows"]
    for (s, gap), r in zip(finish.cases(), rows, strict=True):
        require((s, gap) == (r["spec"], r["gap"]) and r["ok"], s)
        if gap > 0.:
            e, = r["edits"]
            require(e["q"] == s["q"] and plate.good(e)
                    and finish.trim.target(s, e["q"]) == (e["expected"], e["slopes"]), s)
        else:
            require("reaches the stock perimeter" in r["direct"] == r["capture"], s)
    counts = Counter()
    for s, r in zip(finish.positive(), read(folder, "fmotion8")["rows"], strict=True):
        require(r["spec"] == s and plate.valid(r["mesh"]) and plate.analytical(r["seeding"]), s)
        require((r["target"], r["expected"]) == finish.trim.target(s, s["q"]), s)
        require(abs(r["volume"]/r["target"]-1.) < .01 and all(
            abs(a/b-1.) < .01 if b else abs(a) < 1e-7 for a, b in zip(r["rates"], r["expected"], strict=True)), s)
        for (name, h), q in zip(product((*finish.trim.NAMES, "mixed"), finish.steps(s)), r["probes"], strict=True):
            require((name, h) == (q["name"], q["step"]), s)
            require([e["sign"] for e in q["ends"]] == [1, -1], s)
            for e in q["ends"]:
                corners.paired.check_mass(e)
                require(e["fresh"], s)
            if q["ok"]:
                require(all(e["layout"] and e["replay"] and max(e["position"], e["normal"]) < 1e-7
                            for e in q["ends"]), s)
                require(max(q["errors"].values()) < 1e-6 and max(plate.mass_errors(q)) < 1e-6, s)
                counts["pass"] += 1
            else:
                require(s["q"][3] > .3999 and any(
                    "corner subdivision changed" in e.get("error", "") for e in q["ends"]), (s, q))
                counts["recapture"] += 1
    require(counts == {"pass": 208, "recapture": 44}, counts)
    print("finished lips", dict(counts))


def sensitivity(folder):
    counts = {h: Counter() for h in finish.SWEEP}
    programs = (s for s, gap in finish.cases() if gap == 1e-5)
    for s, r in zip(programs, read(folder, "sweep")["rows"], strict=True):
        require(r["spec"] == s and plate.valid(r["mesh"]) and plate.analytical(r["seeding"]), s)
        for (name, h), q in zip(product((*finish.trim.NAMES, "mixed"), finish.SWEEP), r["probes"], strict=True):
            require((name, h) == (q["name"], q["step"]) and [e["sign"] for e in q["ends"]] == [1, -1], s)
            for e in q["ends"]:
                corners.paired.check_mass(e)
                require(e["fresh"], s)
            if any("corner subdivision changed" in e.get("error", "") for e in q["ends"]):
                require(not q["ok"], s)
                counts[h]["recapture"] += 1
            else:
                require(q["ok"] and all(e["layout"] and e["replay"] for e in q["ends"])
                        and max(q["errors"].values()) < 1e-6, s)
                counts[h]["moment miss" if max(plate.mass_errors(q)) >= 1e-6 else "pass"] += 1
    print("sweep", counts)


def trials(folder):
    for k, hits, pairs in ((1, 0, 0), (2, 24, 336), (3, 32, 456), (4, 36, 504), (5, 12, 168)):
        builds = read(folder, f"geometry{k}")["rows"]
        movement = read(folder, f"motion{k}")["rows"]
        for s, g, m in zip(specs(), builds, movement, strict=True):
            require(s == g["spec"] == m["spec"], s)
        require(sum(g["ok"] for g in builds) == hits, k)
        require(sum(q["ok"] for m in movement for q in m.get("probes", [])) == pairs, k)
    for s, r in zip(specs(), read(folder, "base")["rows"], strict=True):
        require(s == r["spec"] and "CadBuildError" in r["error"] and not r["ok"], s)
    print("verified initial refusals and first five trials")


def mounting_pilot(folder):
    import validate_mounting_rims as demo
    for s, row in zip(demo.specs(), read(folder, "mountpilot")["rows"], strict=True):
        require(s == row["spec"] and "curved boundary" in row["error"] == row["direct_error"], s)
        e, = row["edits"]
        a = e["reference"]
        require(e["q"] == s["q"] and (e["expected"], e["slopes"]) == demo.target(s, s["q"]), s)
        require(a["valid"] and a["solids"] == 1 and a["error"] < 1e-8 and a["profile"] < 1e-7, s)
    print("three-finish pilot: 24 valid references, 24 refusals")


def regressions(folder):
    corners.patterns.certification(folder, ("cert", "threshold"), corners=True)
    corners.patterns.mounting(folder, corners=True)
    corners.check(folder/"single", False)
    corners.check(folder/"single", True)
    corners.check(folder/"reflected", False, True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--development", action="store_true")
    mode.add_argument("--current", action="store_true")
    args = parser.parse_args()
    if not args.current:
        physical(args.folder, 6)
        replay(args.folder, 4)
        replay(args.folder, 6)
        screen(args.folder, "primary")
        screen(args.folder, "offset")
        if not args.development:
            screen(args.folder, "primary", True)
            trials(args.folder)
            mounting_pilot(args.folder)
    if not args.development:
        finishes(args.folder)
        sensitivity(args.folder)
        final = args.folder if args.current else args.folder/"final"
        physical(final, "")
        replay(final, "")
        screen(final, "primary")
        screen(final, "primary", True)
        screen(final, "offset")
        regressions(final/"reg")
        mixed.timing(args.folder, specs=specs, target=target)

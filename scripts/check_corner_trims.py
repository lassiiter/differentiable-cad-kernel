"""Recheck clear drills at rounded corners and failures on actual stock boundaries."""
import argparse
import math
from pathlib import Path

import check_blend_contact as side
from check_bore_study import require
import check_drilled_edges as exterior
import check_paired_finishes as paired
import check_pattern_rims as patterns
import check_plate_finishes as mixed
from check_separated_motion import read
from probe_bore_web import cases as gaps
from probe_corner_contact import cases, chords
from validate_corner_trims import EDITS, MIX, NAMES, plate, specs, target, timed_specs


def check(folder, reserved, four=False):
    def programs(held):
        return specs(held, four)
    mixed.cohort(folder, reserved, cases=programs, edits=EDITS, names=NAMES, mix=MIX,
                 target=target, order_key="reverse" if four else None)
    rows = read(folder, "reserved" if reserved else "geometry")["rows"]
    for s, r in zip(programs(reserved), rows, strict=True):
        e = r["plain"]
        paired.check_mass(e)
        require(s["q"] == e["q"] and target(s, e["q"], True) == (e["expected"], e["slopes"]), s)
        require(abs(e["native"][0]-e["expected"]) < 1e-7 and math.dist(e["rates"], e["slopes"]) < 1e-7, s)
        kinds = {"PLANE": 6, "CYLINDER": 8 if four else 5}
        require(e["reference"]["kinds"] == kinds, s)
        kinds["CONE" if s["style"] == "chamfer" else "TORUS"] = 1
        require(all(q["direct"]["kinds"] == kinds for q in r["edits"]), s)


def contact(folder):
    for name in ("basecontact", "contact1", "contact2"):
        refused = 0
        for s, r in zip(cases(), read(folder, name)["rows"], strict=True):
            require(r["spec"] == s, s)
            if s["arc"] or -.001 <= s["gap"] <= 0:
                if name == "contact2":
                    require("open boundary" in r["error"] == r["direct_error"] and "mesh" not in r, s)
                    refused += 1
                else:
                    require(not r["mesh"]["closed"] and "CLOSED_SHELL" in r["direct_error"], s)
                continue
            a, b = r["direct"], r["reference"]
            require(a["valid"] and b["valid"] and a["solids"] == b["solids"] == 1
                    and a["error"] < 1e-7 and math.dist(a["centroid"], b["centroid"]) < 1e-7
                    and plate.valid(r["mesh"]), s)
            if s["gap"] > 0.:
                paired.check_mass(dict(native=r["mass"], reference=b))
            else:
                require("plate_moments requires" in r["error"], s)
        print(name, "refused", refused)


def chord_screen(folder):
    for name in ("chordbase", "chord"):
        for s, r in zip(chords(), read(folder, name)["rows"], strict=True):
            b = r["reference"]
            require(r["spec"] == s and b["valid"] and b["solids"] == 1 and b["error"] < 1e-8, s)
            if s["chord"] > 0.:
                paired.check_mass(dict(native=r["mass"], reference=b))
                require(plate.valid(r["mesh"]) and r["direct"]["valid"] and r["direct"]["error"] < 1e-8, s)
            elif s["chord"] == -.001:
                require(not r["mesh"]["closed"] and "mass" not in r and r["direct"]["valid"]
                        and .0064 < r["direct"]["error"] < .0065, s)
            elif ((s["chord"] == -.5 and s["angle"] != 45.)
                  or (name == "chordbase" and s["angle"] == 45. and s["chord"] == -.01)):
                require("WatertightnessSwap" in r["error"] == r["direct_error"], s)
            elif name == "chordbase":
                require(not r["mesh"]["closed"] and "CLOSED_SHELL" in r["direct_error"], s)
            else:
                require("open boundary" in r["error"] == r["direct_error"] and "mesh" not in r, s)
        print(name, "12 supported, 12 refused or open, 3 wrong volumes")


def regressions(folder):
    for reserved in (False, True):
        patterns.check(folder/"pattern", reserved)
        exterior.cohort(folder/"rounded", reserved, True)
        side.static(read(folder/"side", "static-reserved" if reserved else "static"), False, reserved)
    patterns.clearance(folder/"pattern")
    for s, r in zip(exterior.web.inputs(True), read(folder/"rounded", "web")["rows"], strict=True):
        require(s["spec"] == r["spec"] and s["gap"] == r["gap"] and exterior.web.passed(r), s)
    side_checks(folder/"side")


def side_checks(folder):
    for (scope, gap), r in zip(gaps(), read(folder, "web")["rows"], strict=True):
        require((scope, gap) == (r["scope"], r["gap"]), (scope, gap))
        c = r["calls"]
        if gap <= 0.:
            require(c["capture"] == c["step"] and not c["capture"]["accepted"]
                    and "uncertified" in c["capture"]["reason"] and "display" not in r, (scope, gap))
        else:
            a = r["step"]
            require(c["capture"]["accepted"] and c["step"]["accepted"] and a["valid"]
                    and abs(a["volume"]/r["expected"]-1.) < 1e-8 and r["mesh"]["ok"]
                    and r["motion"] and len(r["probes"]) == 8 and all(q["ok"] for q in r["probes"]), gap)
    for name in ("short", "wide"):
        side.clearance(read(folder, name), "final")
    original = Path(__file__).resolve().parents[1]/"docs/results/blend-contact"
    require(read(folder, "edges")["rows"] == read(original, "edges")["rows"], "side trims")


def development(folder):
    patterns.certification(folder, ("base", "base-threshold"))
    patterns.certification(folder, ("cert1", "threshold1", "cert2", "threshold2"), corners=True)
    for name in ("mount1", "mount"):
        patterns.mounting(folder, name, corners=True)
    contact(folder)
    check(folder/"first", False)
    check(folder/"four", False, True)
    check(folder/"single", False)
    check(folder/"reflected", False, True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--development", action="store_true")
    args = parser.parse_args()
    development(args.folder)
    if not args.development:
        check(args.folder/"single", True)
        chord_screen(args.folder)
        regressions(args.folder)
        mixed.timing(args.folder, specs=timed_specs, target=target)

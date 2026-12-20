"""Check all edited mounting plates, first variations and independently rebuilt solids."""
import argparse
import math
from collections import Counter
from itertools import product
from pathlib import Path

import check_arc_clearance as arc
from check_bore_study import require
import check_corner_trims as corners
import check_paired_finishes as paired
import check_pattern_rims as patterns
import check_plate_finishes as plate
from check_separated_motion import read
import probe_counterbores as pilot
import probe_mounting_moments as moments
from validate_mounting_rims import EDITS, MIX, NAMES, specs, target


def cohort(folder, reserved):
    plate.cohort(folder, reserved, cases=specs, edits=EDITS, names=NAMES, mix=MIX,
                 target=target, order_key="reverse")
    geom, motion = ("reserved", "rmotion") if reserved else ("geometry", "motion")
    for s, g, m in zip(specs(reserved), read(folder, geom)["rows"], read(folder, motion)["rows"], strict=True):
        kinds = Counter({"PLANE": 6, "CYLINDER": 7 if s["rounded"] else 3})
        kinds.update("CONE" if style == "chamfer" else "TORUS" for style in s["styles"])
        require(all(e["reference"]["kinds"] == kinds for e in g["edits"]), s)
        require(abs(m["volume"]/m["target"]-1.) < .01 and all(
            abs(a/b-1.) < .01 if b else abs(a) < 1e-7
            for a, b in zip(m["rates"], m["expected"], strict=True)), s)


def counterbores(folder):
    data = read(folder, "counter")
    require(tuple(data["q"]) == pilot.INITIAL, data["q"])
    errors = []
    for s, row in zip(pilot.cases(), data["rows"], strict=True):
        v, rates = pilot.target(s, pilot.INITIAL)
        require(row["spec"] == s and row["expected"] == v and row["slopes"] == rates, s)
        kinds = {"PLANE": 6+s["count"], "CYLINDER": 4*s["rounded"]+2*s["count"]}
        for name in ("reference", "direct", "retained"):
            b = row[name]
            require(b["valid"] and b["solids"] == 1 and b["kinds"] == kinds and b["error"] < 1e-8
                    and math.dist(b["centroid"], row["reference"]["centroid"]) < 1e-7, s)
        require(pilot.valid(row["mesh"]) and plate.analytical(row["seeds"])
                and abs(row["mesh"]["signed_mm3"]/v-1.) < .01, s)
        errors.extend(abs(x/y-1.) for x, y in zip(row["rates"], rates, strict=True))
        require("plate_moments requires" in row["mass_error"] and "mass" not in row, s)
    require(max(errors) < .01, errors)
    motion = []
    for s, row in zip(pilot.cases(), read(folder, "cmotion")["rows"], strict=True):
        require(row["spec"] == s and row["ok"] and pilot.valid(row["mesh"])
                and plate.analytical(row["seeding"]), s)
        for (name, step), q in zip(product((*pilot.NAMES, "mixed"), (1e-5, 5e-6)), row["probes"], strict=True):
            require(q["ok"] and q["name"] == name and q["step"] == step, s)
            require([e["sign"] for e in q["ends"]] == [1, -1], s)
            require(all(e["layout"] and e["fresh"] and e["signature"] and e["replay"]
                        and e["changed"] == 0 and max(e["position"], e["normal"]) < 1e-7
                        for e in q["ends"]), s)
            motion.append(max(q["errors"].values()))
    require(max(motion) < 1e-6, motion)
    print("counterbore pairs", len(motion), "max motion", max(motion))
    print("16 counterbore moment refusals, maximum relative mesh slope error", max(errors))


def regressions(folder):
    counterbores(folder)
    moments.check(folder)
    for reserved in (False, True):
        patterns.check(folder/"pattern", reserved)
        paired.cohort(folder/"paired", reserved)
        corners.check(folder/"corners", reserved)
    paired.contact(folder/"paired")
    paired.moving(folder/"paired")
    patterns.certification(folder, ("cert", "threshold"), corners=True)
    arc.finishes(folder/"arc")
    arc.replay(folder/"arc", "")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--development", action="store_true")
    mode.add_argument("--reserved", action="store_true")
    args = parser.parse_args()
    if not args.reserved:
        patterns.mounting(args.folder, corners=True, multiple=True)
        cohort(args.folder, False)
    if not args.development:
        cohort(args.folder, True)
    if not args.development and not args.reserved:
        regressions(args.folder)
        plate.timing(args.folder, specs=specs, target=target)

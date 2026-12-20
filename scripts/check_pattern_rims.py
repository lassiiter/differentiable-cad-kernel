"""Audit the pattern study from saved JSON or its compressed archive."""
import argparse
from collections import Counter
import math
from pathlib import Path

from check_bore_study import require
import check_paired_finishes as paired
import check_plate_finishes as mixed
from check_separated_motion import read
import probe_mounting_plates as mount
import probe_pattern_certification as cert
from probe_pattern_rims import cases
from probe_pattern_web import limits
from validate_pattern_rims import EDITS, MIX, NAMES, plate, specs, target


def stages(folder):
    for s, before, first, fixed in zip(cases(), *(read(folder, k)["rows"]
                                               for k in ("base", "pilot", "trial")), strict=True):
        require(s == before["spec"] == first["spec"] == fixed["spec"], s)
        require("near selection reaches a curved boundary" in before["error"] == before["direct_error"], s)
        require("plate_moments requires" in first["error"] and "mass" not in first, s)
        require("error" not in fixed and abs(fixed["mass"][0]/fixed["expected"]-1.) < 1e-8, s)
        for r in (before, first, fixed):
            ref = r["reference"]
            require(ref["valid"] and ref["solids"] == 1 and ref["error"] < 1e-8, s)
            if r is before:
                continue
            require(plate.analytical(r["seeds"]) and plate.valid(r["mesh"]), s)
            for k in ("direct", "captured"):
                a = r[k]
                require(a["valid"] and a["solids"] == 1 and a["kinds"] == ref["kinds"]
                        and a["error"] < 1e-6 and math.dist(a["centroid"], ref["centroid"]) < 1e-5, s)
    missed = Counter()
    for s, r, m in zip(specs(), read(folder, "geometry2")["rows"], read(folder, "motion2")["rows"], strict=True):
        require(s == r["spec"] == m["spec"] and len(r["edits"]) == len(EDITS)
                and all(map(plate.good, r["edits"])), s)
        require(len(m["probes"]) == 14 and not m["ok"], s)
        missed.update(q["name"] for q in m["probes"] if not q["ok"])
    require(missed == {"yaw": 96, "mixed": 96}, missed)
    print("initial refusals 12, missing mass 12, first derivative failures", missed)


def clearance(folder):
    counts = Counter()
    for (s, kind, gap), r in zip(limits(), read(folder, "web")["rows"], strict=True):
        require((s, kind, gap) == (r["spec"], r["kind"], r["gap"]) and r["ok"], (s, kind, gap))
        if gap and gap > 0.:
            e, = r["edits"]
            require(e["q"] == s["q"] and (e["expected"], e["slopes"]) == target(s, e["q"]) and plate.good(e), s)
            counts[kind+" clear"] += 1
        else:
            term = "ambiguous" if kind == "tie" else "reaches"
            require(term in r["direct"] == r["capture"] and not r["edits"], s)
            counts[kind+" rejected"] += 1
    print("web", dict(counts))


def check(folder, reserved):
    mixed.cohort(folder, reserved, cases=specs, edits=EDITS, names=NAMES, mix=MIX,
                 target=target, order_key="reverse")
    if not reserved:
        rows = read(folder, "motion")["rows"]
        for a, b in zip(rows[::2], rows[1::2], strict=True):
            require(math.dist(a["contraction"], b["contraction"]) < 1e-7, a["spec"])
        for s, r in zip(list(specs())[::4], read(folder, "layout")["rows"], strict=True):
            require(s == r["spec"] and r["rigid"] < 1e-9 and len(r["edits"]) == 28, s)
            require(all(e["layout"] and e["changed"] == e["removed"] == 0 for e in r["edits"]), s)


def mounting(folder, name="mount", *, corners=False, multiple=False):
    built = 0
    for s, r in zip(mount.cases(), read(folder, name)["rows"], strict=True):
        ref = r["reference"]
        require(r["spec"] == s and ref["valid"] and ref["solids"] == 1 and ref["error"] < 1e-8, s)
        require((r["expected"], r["slopes"]) == mount.target(s, 1.25, .35), s)
        if (s["rounded"] and not corners) or (not multiple and s["count"] > 2):
            term = "cannot certify" if s["rounded"] and not corners else "curved boundary"
            require(term in r["error"] == r["direct_error"] and "mesh" not in r, s)
            continue
        for k in ("direct", "retained"):
            a = r[k]
            require(a["valid"] and a["solids"] == 1 and a["kinds"] == ref["kinds"]
                    and a["error"] < 1e-6 and math.dist(a["centroid"], ref["centroid"]) < 1e-5, s)
        paired.check_mass(dict(native=r["mass"], reference=ref))
        require(plate.valid(r["mesh"]) and plate.analytical(r["seeds"]), s)
        require(abs(r["mesh"]["signed_mm3"]/r["expected"]-1.) < .01, s)
        for k, tol in (("grad", 1e-6), ("rates", .01)):
            require(all(abs(a/b-1.) < tol for a, b in zip(r[k], r["slopes"], strict=True)), s)
        built += 1
    print("mounting plate builds", built)


def certification(folder, names, *, corners=False):
    for name in names:
        passed = 0
        for s, r in zip(cert.cases("threshold" in name), read(folder, name)["rows"], strict=True):
            require(s == r["spec"], s)
            split = not corners and (s.get("delta", 0.) in (-.1, -.01) or (s["corner"] == 1.5 and s["margin"] == 3.))
            cylinders = (4 if s["corner"] else 0) + s["count"]*(3 if split else 1)
            require(r["plain"]["direct"]["kinds"] == {"PLANE": 6, "CYLINDER": cylinders}, s)
            ok = not split and (name != "certbase" or s["count"] <= 2)
            for k in ("plain", "finished"):
                a = r[k]
                require(("mass" in a) == ok, (k, s))
                if not ok and k == "finished":
                    require("curved boundary" in a["error"] == a["direct_error"], s)
                    continue
                b = a["direct"]
                require(b["valid"] and b["solids"] == 1 and b["error"] < 1e-6 and plate.valid(a["mesh"]), s)
                if ok:
                    paired.check_mass(dict(native=a["mass"], reference=b))
            passed += ok
        print(name, passed, "supported")



def screens(folder):
    mounting(folder)
    certification(folder, ("certbase", "cert", "threshold"))


def regressions(folder):
    for reserved in (False, True):
        mixed.cohort(folder/"mixed", reserved)
        paired.cohort(folder/"paired", reserved)
    paired.contact(folder/"paired")
    paired.moving(folder/"paired")
    mixed.bounds(folder/"mixed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--development", action="store_true")
    args = parser.parse_args()
    stages(args.folder)
    clearance(args.folder)
    check(args.folder, False)
    if not args.development:
        check(args.folder, True)
        regressions(args.folder)
        screens(args.folder)
        mixed.timing(args.folder, specs=specs, target=target)

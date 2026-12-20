"""Audit the original failures, development gates and independent plate edits."""
import argparse
from itertools import product
import json
import math
from pathlib import Path
from statistics import median

from check_bore_study import require
import check_drilled_edges as exterior
import check_bore_finish as single
import check_plate_moments as fit
import check_paired_finishes as paired
from check_separated_motion import read
from check_stock_rotation import plate_screen
from probe_pattern_rims import cases as patterns
from probe_plate_corners import corners
from probe_plate_web import limits
from validate_plate_finishes import (
    CHAIN_EDITS, MIX, NAMES, analytical, good, mass_errors, specs, target, valid,
)


def trials(folder):
    for name, expected in (("motion1", 128), ("motion2", 32), ("motion3", 0)):
        rows = read(folder, name)["rows"]
        require(len(rows) == 32 and all(len(r["probes"]) == 12 for r in rows), name)
        require(sum(not q["ok"] for r in rows for q in r["probes"]) == expected, name)
    early = read(folder, "corner3")["rows"]
    require(len(early) == 40 and sum(r["ok"] for r in early) == 18, "early corners")
    require(sum(r["gap"] <= 0. and r["direct"] == r["capture"] == "accepted" for r in early) == 6,
            "corner false positives")
    for s, r in zip(patterns(), read(folder, "pattern")["rows"], strict=True):
        ref = r["reference"]
        require(s == r["spec"] and ref["valid"] and ref["solids"] == 1 and ref["error"] < 1e-8, s)
        require("near selection reaches a curved boundary" in r["error"] == r["direct_error"], s)
    print("patterned stock: 12 refusals")


def timing(folder, *, specs=specs, target=target):
    for s, row in zip(specs(), read(folder, "time")["rows"], strict=True):
        require(row["spec"] == s and len(row["repeats"]) == 8, s)
        volume, rates = target(s, s["q"])
        for sample in [row["first"], *row["repeats"]]:
            require(analytical(sample["seeding"]) and abs(sample["volume"]/volume-1.) < .01, s)
            require(all(abs(a/b-1.) < .01 if b else abs(a) < 1e-7
                        for a, b in zip(sample["rates"], rates, strict=True)), s)
            require(all(sample[k] > 0 for k in ("capture", "gradient", "step", "total", "step_bytes")), s)
    print("timing checked", len(list(specs())), "programs with eight repeats")



def cohort(folder, reserved, *, cases=specs, edits=CHAIN_EDITS, names=NAMES, mix=MIX,
           target=target, order_key="rim_first", steps=None):
    """Recheck geometry and motion, comparing orders when both are specified."""
    geom, motion = ("reserved", "rmotion") if reserved else ("geometry", "motion")
    orders = {False: [], True: []} if order_key else {None: []}
    pairs = []
    matched = {}
    for s, g, m in zip(cases(reserved), read(folder, geom)["rows"], read(folder, motion)["rows"], strict=True):
        require(s == g["spec"] == m["spec"] and g["ok"] and m["ok"], s)
        for factors, e in zip(edits, g["edits"], strict=True):
            q = [x*f for x, f in zip(s["q"], (*factors, 1., 1.), strict=True)]
            require(e["q"] == q and target(s, q) == (e["expected"], e["slopes"]) and good(e), s)
            orders[s[order_key] if order_key else None].append(e)
            if order_key and not reserved:
                key = (json.dumps({k:v for k,v in s.items() if k != order_key}, sort_keys=True), *q)
                prev = matched.setdefault(key, e)
                for k in ("mass", "rates", "mesh_rates"):
                    require(math.dist(prev[k], e[k]) < 1e-8, (s, k))
                for k in ("direct", "captured"):
                    a, b = prev[k], e[k]
                    require(a["kinds"] == b["kinds"] and abs(a["volume"]-b["volume"]) < 1e-6
                            and math.dist(a["centroid"], b["centroid"]) < 1e-7, (s, k))
        require(valid(m["mesh"]) and analytical(m["seeding"])
                and target(s, s["q"]) == (m["target"], m["expected"]), s)
        deltas = steps(s) if steps else (1e-5, 5e-6)
        for (name, step), r in zip(product((*names, "mixed"), deltas), m["probes"], strict=True):
            require(r["name"] == name and r["step"] == step and r["ok"], s)
            require([e["sign"] for e in r["ends"]] == [1, -1], s)
            for e in r["ends"]:
                require(e["layout"] and e["signature"] and e["fresh"] and e["replay"]
                        and e["changed"] == 0 and max(e["position"], e["normal"]) < 1e-7, s)
                paired.check_mass(e)
            grad = m["contraction"]
            rate = sum(a*b for a, b in zip(grad, mix, strict=True)) if name == "mixed" else grad[names.index(name)]
            require(abs(rate/1000.-r["slope"]) < 1e-10, s)
            require(set(r["errors"]) == {"adjoint", "fresh_speed", "fresh_position", "fresh_normal",
                                         "frozen_speed", "frozen_position", "frozen_normal"}, s)
            require(max(r["errors"].values()) < 1e-6 and max(mass_errors(r)) < 1e-6, s)
            pairs.append(r)
    if order_key:
        require(len(orders[False]) == len(orders[True]), geom)
        require(len(matched) == (0 if reserved else len(orders[False])), geom)
    for order, builds in orders.items():
        times = sorted(e["ms"] for e in builds)
        imports = [(e[k], e["reference"]) for e in builds for k in ("direct", "captured")]
        print(geom, dict(**({order_key: order} if order_key else {}), builds=len(builds), steps=len(imports),
              volume=max(a["error"] for a, _ in imports),
              center=max(math.dist(a["centroid"], b["centroid"]) for a, b in imports),
              profile=max(a["profile"] for a, _ in imports),
              mesh_slope=max(abs(a/b-1.) for e in builds for a, b in zip(e["mesh_rates"], e["slopes"]) if b),
              mass_slope=max(abs(a-b)/max(1., abs(b)) for e in builds for a, b in zip(e["rates"], e["slopes"])),
              ms=[median(times), times[math.ceil(.95*len(times))-1], max(times)]))
    print("pairs", len(pairs), "max motion", max(max(r["errors"].values()) for r in pairs),
          "mass", max(max(mass_errors(r)) for r in pairs))


def bounds(folder):
    for name, seq in (("web", limits()), ("corner", ((s, g, None) for s, g in corners()))):
        rows = read(folder, name)["rows"]
        for (s, gap, pick), r in zip(seq, rows, strict=True):
            require((s, gap, pick) == (r["spec"], r["gap"], r["pick"]) and r["ok"], s)
            if gap and gap > 0.:
                e, = r["edits"]
                require(e["q"] == s["q"] and target(s, e["q"]) == (e["expected"], e["slopes"]) and good(e), s)
            else:
                reason = r["direct"]
                require(reason == r["capture"] and ("selection" in reason if pick else
                        "reaches" in reason), (s, gap, reason))
        print(name, len(rows), "accepted", sum(bool(r["edits"]) for r in rows))
    for name in ("replay4", "replay"):
        seq = (s for s, gap in corners() if gap == .001)
        for s, r in zip(seq, read(folder, name)["rows"], strict=True):
            require(s == r["spec"], s)
            for gap, e in zip((.002, .001001, .000999, .0005, .0001, .00001), r["ends"], strict=True):
                require(gap == e["gap"] and e["signature"] and valid(e["fresh"]), (s, gap))
                require(e["layout"] == (gap > .0005), (s, gap))
                for k in ("position", "normal"):
                    if gap in (.001001, .000999):
                        require(e[k] < 1e-7, (s, e))
                    else:
                        require(e[k] == ("size" if name == "replay4" and not e["layout"] else "DiffError"), (s, e))
    print("replay: 16 local edits, 32 recaptures")


def regressions(folder):
    single.cohort(folder/"single", "geometry", "motion", single.cases())
    single.cohort(folder/"single", "displaced", "moved", single.displaced(811303))
    single.cohort(folder/"single", "reserved", "independent", single.displaced(821097))
    for reserved in (False, True):
        fit.cohort(folder/"fit", reserved)
        paired.cohort(folder/"paired", reserved)
    paired.moving(folder/"paired")
    paired.contact(folder/"paired")
    for chain, key in ((False, "sharp"), (True, "rounded")):
        for reserved in (False, True):
            exterior.cohort(folder/key, reserved, chain)
        rows = read(folder/key, "web")["rows"]
        for s, r in zip(exterior.web.inputs(chain), rows, strict=True):
            require(s["spec"] == r["spec"] and s["gap"] == r["gap"] and exterior.web.passed(r), s)
        print(key, len(rows), "clearance checks")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--development", action="store_true")
    args = parser.parse_args()
    trials(args.folder)
    plate_screen(read(args.folder, "base"))
    cohort(args.folder, False)
    bounds(args.folder)
    regressions(args.folder)
    if not args.development:
        cohort(args.folder, True)
        timing(args.folder)

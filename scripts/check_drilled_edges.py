"""Recompute the sharp-stock, clearance and regression gates from saved records."""
import argparse
from itertools import product
import math
from pathlib import Path
from statistics import median

from check_bore_study import require
import check_paired_finishes as paired
from check_separated_motion import read
from probe_drilled_edges import chain_cases, CHAIN_EDITS, CHAIN_NAMES, cases, closed, EDITS, good, mass_errors, NAMES
import probe_drilled_edge_web as web
from validate_bore_arrays import analytical, valid


def cohort(folder, reserved, chain=False):
    specs, edits, names = (chain_cases, CHAIN_EDITS, CHAIN_NAMES) if chain else (cases, EDITS, NAMES)
    picked = {}
    geometry, motion = ("reserved", "rmotion") if reserved else ("geometry", "motion")
    builds, probes = [], []
    for spec, g, m in zip(specs(reserved), read(folder, geometry)["rows"],
                          read(folder, motion)["rows"], strict=True):
        require(spec == g["spec"] == m["spec"] and g["ok"] and m["ok"], spec)
        for factors, q in zip(edits, g["edits"], strict=True):
            x = [v*f for v, f in zip(spec["values"], (*factors, 1., 1.), strict=True)]
            if chain and not reserved:
                key = (spec["style"], spec["near"][2], *x)
                result = (q["native"], q["mesh"], q["direct"], q["retained"])
                require(picked.setdefault(key, result) == result, spec)
            require(q["values"] == x and (q["target"], q["slopes"]) == closed(spec, x)
                    and good(spec, q), spec)
            builds.append(q)
        require(valid(m["mesh"]) and analytical(m["seeding"]), spec)
        for (name, step), r in zip(product((*names, "mixed"), (1e-5, 5e-6)), m["probes"], strict=True):
            require(r["name"] == name and r["step"] == step and r["ok"], spec)
            require([e["sign"] for e in r["ends"]] == [1, -1], spec)
            for e in r["ends"]:
                require(e["layout"] and e["signature"] and e["fresh"] and e["replay"]
                        and e["changed"] == 0 and max(e["position"], e["normal"]) < 1e-7, spec)
                paired.check_mass(e)
            require(set(r["errors"]) == {"adjoint", "fresh_speed", "fresh_position", "fresh_normal",
                                         "frozen_speed", "frozen_position", "frozen_normal"}, spec)
            require(max(r["errors"].values()) < 1e-6 and max(mass_errors(r)) < 1e-6, spec)
            probes.append(r)
    imports = [(q[k], q["reference"], q["native"]) for q in builds for k in ("direct", "retained")]
    times = sorted(q["ms"] for q in builds)
    print(geometry, dict(builds=len(builds), imports=len(imports), probes=len(probes),
          volume=max(x["error"] for x, _, _ in imports),
          centroid=max(math.dist(x["centroid"], ref["centroid"]) for x, ref, _ in imports),
          profile=max(x["profile"] for x, _, _ in imports),
          mass=max(abs(v[0]/x["volume"]-1.) for x, _, v in imports),
          center=max(math.dist([z/v[0] for z in v[1:]], x["centroid"]) for x, _, v in imports),
          mesh=max(abs(q["mesh"]["signed_mm3"]/q["target"]-1.) for q in builds),
          mesh_rates=[max(abs(q["mesh_rates"][k]/q["slopes"][k]-1.) for q in builds) for k in range(len(names)-2)],
          rates=max(abs(a-b)/max(1., abs(b)) for q in builds for a,b in zip(q["rates"], q["slopes"], strict=True)),
          mesh_errors=max(max(r["errors"].values()) for r in probes),
          mass_errors=[max(r["mass_errors"][k] for r in probes) for k in range(4)],
          times_ms=[median(times), times[math.ceil(.95*len(times))-1], max(times)]))


def controls(folder):
    for s, r in zip(web.inputs(), read(folder, "web")["rows"], strict=True):
        require(s["spec"] == r["spec"] and s["gap"] == r["gap"] and web.passed(r), s)
    for i, (old, new) in enumerate(zip(read(folder, "base")["rows"], read(folder, "outer")["rows"], strict=True)):
        require(old["treatment"] == new["treatment"] and old["rounded"] == new["rounded"], i)
        if old["rounded"] and "refusal" in new:
            require("tangent-chain" in new["refusal"] and new["refusal"] == new["step"]["refusal"], i)
        else:
            if not old["rounded"]:
                require(old["step"]["kinds"]["PLANE"] == 1542 and old["seeding"]["local_probe_steps"] == 2, i)
            require(new["step"]["kinds"] == new["occt"]["kinds"] and new["step"]["valid"]
                    and new["step"]["error"] < 1e-6 and analytical(new["seeding"]), i)
    print("112 web decisions and four original controls")


def chain_controls(folder):
    for old, new in zip(read(folder, "base")["rows"], read(folder, "outer")["rows"], strict=True):
        require(old["treatment"] == new["treatment"] and old["rounded"] == new["rounded"], old)
        if old["rounded"]:
            require("tangent-chain" in old["refusal"] and old["refusal"] == old["step"]["refusal"], old)
        require(new["step"]["kinds"] == new["occt"]["kinds"] and new["step"]["valid"] and
                new["step"]["error"] < 1e-6 and analytical(new["seeding"]) and valid(new["mesh"]), new)
    for s, r in zip(web.inputs(True), read(folder, "web")["rows"], strict=True):
        require(s["spec"] == r["spec"] and s["gap"] == r["gap"] and web.passed(r), s)
    counts = {}
    for s, r in zip(web.limits(), read(folder, "limit")["rows"], strict=True):
        require(s["spec"] == r["spec"] and s["gap"] == r["gap"] and r["corner"], s)
        require(web.passed(r), r)
        if s["gap"] > 0.:
            n = r["mesh"]["vertices"]
            require(counts.setdefault(s["spec"]["style"], n) == n, s)
    print("112 web and 28 collapse decisions, four controls, vertices", counts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--regression", action="store_true")
    parser.add_argument("--chain", action="store_true")
    args = parser.parse_args()
    for reserve in (False, True):
        cohort(args.folder, reserve, args.chain)
    if args.chain:
        chain_controls(args.folder)
    else:
        controls(args.folder)
    if args.regression:
        reg = args.folder/"reg"
        if args.chain:
            for reserve in (False, True):
                cohort(reg, reserve)
            controls(reg)
            reg = reg/"reg"
        for reserve in (False, True):
            paired.cohort(reg, reserve)
        paired.contact(reg)
        paired.moving(reg)

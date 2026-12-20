"""Recompute the stepped plate gates from the individual saved measurements."""
import argparse
from itertools import product
import math
from pathlib import Path

import numpy as np

import probe_obround_slots as slots
from check_bore_study import require
from check_paired_finishes import check_mass
from check_separated_motion import read
from validate_stepped_cavities import (
    MIX, NAMES, cases, edits, exact, good, pilot, plate, target,
)


def stats(label, values):
    q = np.asarray(values)
    print(label, q.size, "median", np.median(q), "p95", np.quantile(q, .95), "max", q.max())


def cohort(folder, reserved=False, trial=0, confirmation=False):
    g, m = ("reserved", "rmotion") if reserved else ("geometry", "motion")
    if confirmation:
        require(reserved, "confirmation requires randomized cases")
        g, m = "confirmation", "xmotion"
    if trial == 2:
        g, m = "g2", "m2"
    geom, motion = (read(folder, k) for k in (g, m))
    require(geom["extension"] == motion["extension"], g)
    require(geom["reserved"] == motion["reserved"] == reserved, g)
    require(all(x.get("confirmation", False) == confirmation for x in (geom, motion)), g)
    builds, pairs, failed, changed = [], [], [], []
    values, deriv, mesh = [], [], []
    for s, a, b in zip(cases(reserved, confirmation), geom["rows"], motion["rows"], strict=True):
        require(s == a["spec"] == b["spec"] and a["ok"], s)
        n = s["count"]
        kinds = {"PLANE": 6+n, "CYLINDER": 4*s["rounded"]+n*(2-int(s["blind"]))}
        for f, e in zip(edits(s), a["edits"], strict=True):
            x = [v*r for v, r in zip(s["q"], (*f, 1., 1.), strict=True)]
            require(e["q"] == x and (e["expected"], e["slopes"]) == target(s, x), s)
            require(good(s, e) and e["reference"]["kinds"] == kinds, (s, x))
            ref, jac = exact(s, x)
            for k in ("coarse", "fine"):
                q = np.asarray(e[k])
                require(q.shape == (4, len(x)+1), s)
                values.append(np.max(abs(q[:, 0]-ref)/np.maximum(1., abs(ref))))
                deriv.append(np.max(abs(q[:, 1:]-jac)/np.maximum(1., abs(jac))))
            builds.append(e)
            mesh.append(max(abs(u/v-1.) for u, v in zip(e["mesh_rates"], e["slopes"], strict=True) if v))
        require(plate.analytical(b["seeding"]) and plate.valid(b["mesh"]), s)
        require((b["target"], b["expected"]) == target(s, s["q"]), s)
        require(abs(b["volume"]/b["target"]-1.) < .01 and all(
            abs(u/v-1.) < .01 if v else abs(u) < 1e-7
            for u, v in zip(b["rates"], b["expected"], strict=True)), s)
        k = int(s["blind"])
        names = NAMES[k:]
        jac = exact(s, s["q"])[1]
        contraction = np.array([1., .04, -.03, .05]) @ jac
        require(np.max(abs(b["contraction"]-contraction)) < 1e-7, s)
        for (name, step), q in zip(product((*names, "mixed"), (1e-5, 5e-6)), b["probes"], strict=True):
            require((name, step) == (q["name"], q["step"]), s)
            rate = contraction @ MIX[k:] if name == "mixed" else contraction[names.index(name)]
            require(abs(rate/1000.-q["slope"]) < 1e-10, s)
            require([e["sign"] for e in q["ends"]] == [1, -1] and max(plate.mass_errors(q)) < 1e-6, s)
            require(max(q["errors"].values()) < 1e-6, s)
            for e in q["ends"]:
                check_mass(e)
                require(e["fresh"] and e["signature"] and e["replay"], s)
                if e["layout"]:
                    require(e["changed"] == 0 and max(e["position"], e["normal"]) < 1e-7, s)
                else:
                    require(trial and (s["blind"] or trial == 5) and not q["ok"], s)
                    changed.append(e)
            if not q["ok"]:
                require(trial and (s["blind"] or trial == 5) and any(not e["layout"] for e in q["ends"]), s)
                failed.append(q)
            else:
                require(len(q["errors"]) == 7, s)
            pairs.append(q)
        require(b["ok"] == all(q["ok"] for q in b["probes"]), s)
    if trial:
        expected = {2: (62, 112), 3: (62, 112), 4: (14, 20), 5: (33, 57)}[trial]
        require((len(failed), len(changed)) == expected, g)
        if trial == 5:
            order = read(folder, "order")
            require(order["extension"] == motion["extension"], m)
            edits_changed = [(i, q["name"], q["step"], e["sign"], e["changed"])
                             for i, row in enumerate(motion["rows"]) for q in row["probes"]
                             for e in q["ends"] if not e["layout"]]
            for key, row in zip(edits_changed, order["rows"], strict=True):
                require(key == tuple(row[k] for k in ("index", "name", "step", "sign", "changed")), key)
                require(row["missing"] == row["added"] == 0, key)
        if trial == 4:
            require(all(q["name"] in ("tilt", "mixed") for q in failed), g)
    print(g, "builds", len(builds), "pairs", len(pairs), "misses", len(failed), "layout changes", len(changed))
    stats("STEP volume", [e[k]["error"] for e in builds for k in ("direct", "captured")])
    stats("STEP center", [math.dist(e[k]["centroid"], e["reference"]["centroid"])
                          for e in builds for k in ("direct", "captured")])
    stats("profile", [e[k]["profile"] for e in builds for k in ("direct", "captured")])
    stats("mesh slope", mesh)
    stats("values", values)
    stats("derivatives", deriv)
    stats("motion", [max(q["errors"].values()) for q in pairs if q["ok"]])
    stats("mass", [max(plate.mass_errors(q)) for q in pairs])


def counterbores(folder, name, *, baseline=False):
    for s, row in zip(pilot.cases(), read(folder, name)["rows"], strict=True):
        require(s == row["spec"] and pilot.target(s, pilot.INITIAL) == (row["expected"], row["slopes"]), s)
        require(pilot.valid(row["mesh"]) and plate.analytical(row["seeds"]), s)
        ref = row["reference"]
        for k in ("reference", "direct", "retained"):
            a = row[k]
            require(a["solids"] == 1 and a["valid"] and a["error"] < 1e-8 and a["kinds"] == ref["kinds"]
                    and math.dist(a["centroid"], ref["centroid"]) < 1e-7, s)
        if baseline:
            require("plate_moments requires" in row["mass_error"] and "mass" not in row, s)
        else:
            check_mass(dict(native=row["mass"], reference=ref))
            require(math.dist(row["grad"], row["slopes"]) < 1e-7, s)
    print(name, "16 verified refusals" if baseline else "16 integrated solids")


def pilot_checks(folder):
    counterbores(folder, "counter")
    for s, r in zip(pilot.cases(), read(folder, "cmotion")["rows"], strict=True):
        require(r["ok"] and s == r["spec"] and plate.analytical(r["seeding"]), s)
        for (name, step), q in zip(product((*pilot.NAMES, "mixed"), (1e-5, 5e-6)), r["probes"], strict=True):
            require(q["ok"] and (name, step) == (q["name"], q["step"]), s)
            require(max(q["errors"].values()) < 1e-6 and [e["sign"] for e in q["ends"]] == [1, -1], s)
            require(all(e["fresh"] and e["signature"] and e["layout"] and e["replay"] and e["changed"] == 0
                        and max(e["position"], e["normal"]) < 1e-7 for e in q["ends"]), s)
    print("128 original counterbore probe pairs")
    for spec, row in zip(slots.cases(), read(folder, "slot")["rows"], strict=True):
        require(spec == row["spec"] and slots.target(spec, spec["q"]) == (row["expected"], row["slopes"]), spec)
        ref = row["reference"]
        require(ref["solids"] == 1 and ref["valid"] and ref["error"] < 1e-8, spec)
        for k in ("direct", "retained"):
            a = row[k]
            require(a["valid"] and a["solids"] == 1 and a["error"] < 1e-8
                    and math.dist(a["centroid"], ref["centroid"]) < 1e-7, spec)
            require(a["kinds"] == {"PLANE": 8 if spec["cut"] else 4,
                                   "CYLINDER": 4 if spec["split"] else 2}, spec)
        require(slots.valid(row["mesh"]) and abs(row["mesh"]["signed_mm3"]/row["expected"]-1.) < .01, spec)
        require(all(abs(a/b-1.) < .01 for a, b in zip(row["rates"], row["slopes"], strict=True)), spec)
        require(row["seeds"]["local_probe_steps"] == 2 and row["seeds"]["full_fallback_params"] == 0, spec)
    print("16 obround controls with two numerical seed steps each")
    changed = passes = misses = 0
    for s, r in zip(slots.cases(), read(folder, "smotion")["rows"], strict=True):
        require(s == r["spec"] and (r["target"], r["expected"]) == slots.target(s, s["q"]), s)
        require(r["seeding"]["local_probe_steps"] == 2 and slots.valid(r["mesh"]), s)
        for (name, h), q in zip(product(("radius", "span", "mixed"), (1e-5, 5e-6)), r["probes"], strict=True):
            require((name, h) == (q["name"], q["step"]) and [e["sign"] for e in q["ends"]] == [1, -1], s)
            for e in q["ends"]:
                require(e["fresh"] and e["replay"] and e["signature"] and max(e["position"], e["normal"]) < 1e-7, s)
                require(e["layout"] == (e["changed"] == 0), s)
                if not e["layout"]:
                    require(not s["cut"], s)
                    changed += 1
            miss = s["cut"] and s["angle"] == 27. and s["q"][0] == 1. and name != "span"
            if miss:
                require(not q["ok"] and min(q["errors"][k] for k in ("fresh_speed", "frozen_speed")) > 1e-4, s)
                misses += 1
            else:
                require(max(q["errors"].values()) < 1e-6 and q["ok"] == all(e["layout"] for e in q["ends"]), s)
                passes += q["ok"]
    require((changed, passes, misses) == (77, 44, 8), (changed, passes, misses))
    print("slots: 77 changed layouts, 44 passing pairs, eight speed misses on matched layouts")


def local_checks(folder):
    for sweep in (False, True):
        key = "sweep" if sweep else "local"
        specs = ([dict(cut=True, split=False, angle=27.+i/20., q=[1., 6.]) for i in range(-20, 21)]
                 if sweep else list(slots.cases()))
        steps = (1e-5,) if sweep else (1e-5, 5e-6)
        rows = read(folder, key)["rows"]
        failed = 0
        errors = []
        for (s, h), r in zip(product(specs, steps), rows, strict=True):
            require(s == r["spec"] and h == r["step"], (s, h))
            misses = r["misses"]
            require((r["maximum"] > 1e-6) == bool(misses), s)
            if misses:
                failed += 1
                require(s["cut"] and s["q"][0] == 1., s)
            for m in misses:
                x, y, z = m["xyz"]
                dx = x - math.copysign(s["q"][1]/2., x)
                require(abs(x) > s["q"][1]/2. and abs(math.hypot(dx, y)-1.) < 1e-8, m)
                require(0. < m["plane_gap"] == abs(abs(y)-1.) < 1e-4, m)
                require([dx, y, 0.] == m["radial"] and math.dist(m["replay"], m["radial"]) < 1e-8, m)
                extra = [(1.-abs(y))/dx, math.copysign(1., y), 0.]
                require(extra == m["extra_plane"], m)
                errors.append(math.dist(extra, m["forward"]))
        require((failed, len(errors)) == ((29, 79) if sweep else (4, 12)), key)
        print(key, failed, "affected probes,", len(errors), "samples")
        stats("extra plane estimate", errors)


def timing(folder):
    data = read(folder, "time")
    for s, row in zip(cases(), data["rows"], strict=True):
        require(s == row["spec"] and len(row["repeats"]) == 8, s)
        m, jac = exact(s, s["q"])
        for r in [row["first"], *row["repeats"]]:
            require(np.max(abs(m-r["moments"])) < 1e-7 and np.max(abs(jac.T-r["rates"])) < 1e-7, s)
            require(min(r[k] for k in ("capture", "values", "jacobian")) > 0, s)
    for blind, n in product((False, True), (1, 2)):
        for k in ("capture", "values", "jacobian"):
            stats(("blind" if blind else "stepped", n, k), [
                v[k] for r in data["rows"] if r["spec"]["blind"] == blind and r["spec"]["count"] == n
                for v in r["repeats"]])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--development", action="store_true")
    mode.add_argument("--early", action="store_true")
    mode.add_argument("--reserved", action="store_true")
    mode.add_argument("--confirmation", action="store_true")
    args = parser.parse_args()
    if args.early:
        counterbores(args.folder, "pilot", baseline=True)
        counterbores(args.folder, "new2")
        cohort(args.folder, trial=2)
        cohort(args.folder, trial=3)
        cohort(args.folder/"final", trial=4)
        cohort(args.folder/"current")
        cohort(args.folder/"current", reserved=True, trial=5)
    elif args.development:
        cohort(args.folder)
    elif args.reserved:
        cohort(args.folder, reserved=True)
    elif args.confirmation:
        cohort(args.folder, reserved=True, confirmation=True)
    else:
        cohort(args.folder)
        cohort(args.folder, reserved=True)
        cohort(args.folder, reserved=True, confirmation=True)
        timing(args.folder)
        pilot_checks(args.folder)
        local_checks(args.folder)

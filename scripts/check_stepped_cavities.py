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


def cohort(folder, reserved=False, early=False):
    g, m = ("reserved", "rmotion") if reserved else ("geometry", "motion")
    if early:
        g, m = "g2", "m2"
    geom, motion = (read(folder, k) for k in (g, m))
    require(geom["extension"] == motion["extension"], g)
    require(geom["reserved"] == motion["reserved"] == reserved, g)
    builds, pairs, failed, changed = [], [], [], []
    values, deriv, mesh = [], [], []
    for s, a, b in zip(cases(reserved), geom["rows"], motion["rows"], strict=True):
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
                    require(early and s["blind"] and not q["ok"], s)
                    changed.append(e)
            if not q["ok"]:
                require(early and s["blind"] and any(not e["layout"] for e in q["ends"]), s)
                failed.append(q)
            else:
                require(len(q["errors"]) == 7, s)
            pairs.append(q)
        require(b["ok"] == all(q["ok"] for q in b["probes"]), s)
    if early:
        require((len(failed), len(changed)) == (62, 112), g)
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


def pilot_checks(folder):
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
    args = parser.parse_args()
    if not args.reserved:
        cohort(args.folder, early=args.early)
    if not args.development and not args.early:
        cohort(args.folder, reserved=True)
        if not args.reserved:
            timing(args.folder)
            pilot_checks(args.folder)

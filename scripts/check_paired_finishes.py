"""Verify the recorded geometry, derivatives, mutation and contact gates."""
import argparse
from collections import Counter
from itertools import product
import math
from pathlib import Path
from statistics import median

from check_bore_study import require
from check_separated_motion import read
from probe_paired_finishes import cases, good, EDITS, NAMES
from probe_paired_motion import mass_errors
import probe_paired_web as web
from validate_bore_arrays import analytical, valid


def baseline(folder):
    for spec, r in zip(cases(), read(folder, "base")["rows"], strict=True):
        e, = r["edits"]
        ref = e["reference"]
        require(spec == r["spec"] and e["stage"] == "capture" and not r["ok"]
                and ref["valid"] and ref["solids"] == 1 and max(ref["profiles"]) < 1e-7
                and "cannot certify the distance" in r["error"], spec)


def check_mass(e):
    ref = e["reference"]
    v, *m = e["native"]
    require(ref["valid"] and ref["solids"] == 1 and abs(v/ref["volume"]-1.) < 1e-8
            and math.dist([x/v for x in m], ref["centroid"]) < 1e-7, e)


def cohort(folder, reserved):
    geom, motion = ("reserved", "rmotion") if reserved else ("geometry", "motion")
    builds, pairs = [], []
    for s, g, m in zip(cases(reserved), read(folder, geom)["rows"], read(folder, motion)["rows"], strict=True):
        require(s == g["spec"] == m["spec"] and g["ok"] and m["ok"], s)
        for factors, q in zip(EDITS, g["edits"], strict=True):
            x = [a*b for a, b in zip(s["values"], factors+[1., 1.], strict=True)]
            require(q["q"] == x and q["factors"] == factors and good(q), s)
            builds.append(q)
        require(valid(m["mesh"]) and analytical(m["seeding"]) and abs(m["volume"]/m["target"]-1.) < .01, s)
        require(len(m["rates"]) == len(NAMES) and all(
            (abs(a/b-1.) < .01 if b else abs(a) < 1e-7)
            for a, b in zip(m["rates"], m["expected"], strict=True)), s)
        check_mass(m)
        for (name, step), q in zip(product((*NAMES, "mixed"), (1e-5, 5e-6)), m["probes"], strict=True):
            require(q["name"] == name and q["step"] == step and q["ok"], s)
            require([e["sign"] for e in q["ends"]] == [1, -1], s)
            for e in q["ends"]:
                require(e["layout"] and e["signature"] and e["fresh"] and e["replay"]
                        and e["changed"] == 0 and max(e["position"], e["normal"]) < 1e-7, s)
                check_mass(e)
            require(set(q["errors"]) == {"adjoint", "fresh_speed", "fresh_position", "fresh_normal",
                                         "frozen_speed", "frozen_position", "frozen_normal"}, s)
            require(max(q["errors"].values()) < 1e-6 and max(mass_errors(q)) < 1e-6, s)
            pairs.append(q)
    imports = [(b[k], b["reference"], b["native"]) for b in builds for k in ("direct", "retained")]
    print(geom, dict(builds=len(builds), steps=len(imports), probes=len(pairs),
          profile=max(max(q["profiles"]) for q, _, _ in imports),
          volume=max(q["error"] for q, _, _ in imports),
          center=max(math.dist(q["centroid"], r["centroid"]) for q, r, _ in imports),
          native_volume=max(abs(v["volume"]/q["volume"]-1.) for q, _, v in imports),
          native_center=max(math.dist(q["centroid"], v["centroid"]) for q, _, v in imports),
          mesh=max(abs(q["mesh"]["signed_mm3"]/q["reference"]["volume"]-1.) for q in builds),
          min_cosine=min(q["mesh"]["min_cos"] for q in builds),
          directional=max(max(q["errors"].values()) for q in pairs),
          mass=[max(q["mass_errors"][j] for q in pairs) for j in range(4)],
          median_ms=1000*median(q["seconds"] for q in builds),
          max_ms=1000*max(q["seconds"] for q in builds)))


def moving(folder):
    fixed = read(folder, "rmotion")["rows"]
    count = 0
    for r, q in zip(fixed, read(folder, "moving")["rows"], strict=True):
        require(q.pop("moving") and not r.pop("moving", False), r["spec"])
        # Moving the selector within a fixed branch must not change
        # any geometric measurement, seed count, rate or probe.
        require(q == r, r["spec"])
        count += len(q["probes"])
    print("moving", count)


def contact(folder):
    summary = Counter()
    for spec, r in zip(web.inputs(), read(folder, "web")["rows"], strict=True):
        require(all(r[k] == value for k, value in spec.items()) and web.passed(r), spec)
        summary["opposite" if not r["spec"]["caps"][1] else
                ("clear" if r["clear"] else "refused")] += 1
    print("web", dict(summary))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    baseline(args.folder)
    cohort(args.folder, False)
    cohort(args.folder, True)
    contact(args.folder)
    moving(args.folder)

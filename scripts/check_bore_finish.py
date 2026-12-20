"""Re-evaluate development and reserved bore finish gates from saved evidence."""

import argparse
from itertools import product
import math
from pathlib import Path

from check_bore_geometry import EDITS, passed
from check_bore_study import require
from check_separated_motion import read
from probe_bore_density import DENSITIES
from probe_bore_rims import cases, displaced, outside
from validate_bore_arrays import analytical, valid


def cohort(folder, geo, motion, specs):
    specs = [s for s in specs if s["treatment"] != "plain"]
    builds, pairs = [], []
    for spec, g, m in zip(specs, read(folder, geo)["rows"], read(folder, motion)["rows"], strict=True):
        require(g["spec"] == m["spec"] == spec, spec)
        for factors, edit in zip(EDITS, g["edits"], strict=True):
            require(edit["factors"] == list(factors) and passed(edit) and edit["ok"], spec)
            require(edit["params"] == [spec.get("radius", 2.)*factors[0], spec["size"]*factors[1]], spec)
            require(edit["reference"]["kinds"]["CONE" if spec["treatment"] == "chamfer" else "TORUS"] == 1, spec)
            builds.append(edit)
        require(m["ok"] and analytical(m["seeding"]) and valid(m["mesh"]), spec)
        require(abs(m["volume"]/m["target"]-1) < .01 and m["expected"] == g["edits"][0]["expected"], spec)
        require(all(abs(a/b-1) < .01 for a, b in zip(m["rates"], m["expected"], strict=True)), spec)
        for (name, step), q in zip(product(("drill", "finish", "mixed"), (1e-5, 5e-6)), m["probes"], strict=True):
            require(q["ok"] and q["name"] == name and q["step"] == step, spec)
            require([e["sign"] for e in q["ends"]] == [1, -1], spec)
            for e in q["ends"]:
                require(e["layout"] and e["signature"] and e["fresh"] and e["replay"]
                        and e["changed"] == 0 and max(e["position"], e["normal"]) < 1e-7, spec)
            require(set(q["errors"]) == {"adjoint", "fresh_speed", "fresh_position", "fresh_normal",
                                         "frozen_speed", "frozen_position", "frozen_normal"}, spec)
            require(max(q["errors"].values()) < 1e-6, spec)
            pairs.append(q)
    steps = [(b[s], b["reference"]) for b in builds for s in ("direct", "retained")]
    print(geo, dict(builds=len(builds), steps=len(steps), pairs=len(pairs),
                    profile=max(x["profile_error"] for x, _ in steps),
                    volume=max(x["error"] for x, _ in steps),
                    center=max(math.dist(x["centroid"], ref["centroid"]) for x, ref in steps),
                    mesh=max(abs(b["mesh"]["signed_mm3"]/b["target"]-1) for b in builds),
                    rates=[max(abs(b["rates"][k]/b["expected"][k]-1) for b in builds) for k in (0, 1)],
                    directional=max(max(q["errors"].values()) for q in pairs)))


def controls(folder):
    for (case, n), row in zip(product((1, 3, 6, 8), DENSITIES), read(folder, "density")["rows"], strict=True):
        require((row["case"], row["n"]) == (case, n) and valid(row["mesh"]), row)
    for spec, row in zip(cases(), read(folder, "original")["rows"], strict=True):
        require(all(row[k] == v for k, v in spec.items()), spec)
        require(row["valid"] and analytical(row["seeding"]) and row["step"]["valid"]
                and row["step"]["error"] < 1e-6 and row["step"]["kinds"] == row["occt"]["kinds"], spec)
    for spec, row in zip(outside(), read(folder, "outer")["rows"], strict=True):
        require(all(row[k] == v for k, v in spec.items()), spec)
        if spec["rounded"] and "refusal" in row:
            require(("all 1 targeted edge" in row["refusal"] or "tangent-chain propagation" in row["refusal"])
                    and row["refusal"] == row["step"]["refusal"], spec)
        else:
            require(row["valid"] and row["step"]["valid"] and row["step"]["error"] < 1e-6
                    and math.dist(row["step"]["centroid"], row["occt"]["centroid"]) < 1e-5, spec)
    print("32 density checks, 10 original builds, 4 exterior controls")


def additional(folder):
    errors = []
    for spec, row in zip(product((False, True), (False, True), (0., 10.)),
                         read(folder, "placement")["rows"], strict=True):
        require((row["rounded"], row["fillet"], row["cap"]) == spec, spec)
        require(row["valid"] and analytical(row["seeding"]), spec)
        area = 300. - 4*math.pi - row["rounded"]*(4.-math.pi)*1.5**2
        for name, d, rate in zip(("x", "y", "height", "angle"), row["directions"],
                                 row["volume_rates"], strict=True):
            require(d["name"] == name and d["layout"], spec)
            require(abs(rate/area-1.) < .01 if name == "height" else abs(rate) < 1e-7, spec)
            for path in ("fresh", "frozen"):
                errors.extend(d[path][k] for k in ("speed", "position", "normal"))
    require(max(errors) < 1e-6, errors)
    print("32 placement directions", max(errors))

    misses = []
    for spec, row in zip(product((False, True), ("chamfer", "fillet"), ("ABF", "BAF", "AFB")),
                         read(folder, "history")["rows"], strict=True):
        require((row["rounded"], row["treatment"], row["order"]) == spec, spec)
        require(row["occt"]["valid"] and row["occt"]["error"] < 1e-7, spec)
        if spec[2] != "AFB":
            require("curved boundary" in row["refusal"] and row["step"]["refusal"] == row["refusal"], spec)
            continue
        step = row["step"]
        require(row["valid"] and analytical(row["seeding"]) and step["valid"]
                and step["solids"] == 1 and step["kinds"] == row["occt"]["kinds"]
                and step["error"] < 1e-6 and math.dist(step["centroid"], row["occt"]["centroid"]) < 1e-5, spec)
        alpha = 1. if spec[1] == "chamfer" else 2. - math.pi/2.
        require(abs(row["rates"]["r"]/(-math.pi*(40.+.25*alpha))-1.) < .01
                and abs(row["rates"]["other"]/(-30.*math.pi)-1.) < .01, spec)
        err = abs(row["rates"]["size"]/row["slope"]-1.)
        require((err >= .01) == (spec[1] == "fillet"), spec)
        if err >= .01:
            misses.append(err)
    print("12 histories, 8 refusals, 4 imports, finish slope misses", misses)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--development", action="store_true")
    args = parser.parse_args()
    cohort(args.folder, "geometry", "motion", cases())
    cohort(args.folder, "displaced", "moved", displaced(811303))
    controls(args.folder)
    if not args.development:
        cohort(args.folder, "reserved", "independent", displaced(821097))
        additional(args.folder)

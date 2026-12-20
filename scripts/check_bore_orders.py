"""Recompute the single and paired bore gates, including development refusals."""

import argparse
from collections import Counter
from itertools import product
import math
from pathlib import Path

from check_bore_finish import cohort, controls
from check_bore_geometry import passed
from check_bore_study import require
from check_separated_motion import read
from probe_bore_orders import cases, DENSITIES, EDITS, NAMES
import probe_bore_rims as single
from probe_finish_web import GAPS
from validate_bore_arrays import analytical, valid


def histories(folder, reserved):
    prefix = "reserved-" if reserved else ""
    records = [read(folder, prefix+key)["rows"] for key in ("geometry", "motion", "density")]
    builds, pairs, densities = [], [], []
    for i, (spec, g, m, d) in enumerate(zip(cases(reserved), *records, strict=True)):
        for row in (g, m, d):
            require(row["spec"] == spec and row["ok"], (prefix, i, row.get("error")))
        dims = [spec["radius"], spec["other"], spec["size"]]
        for factors, edit in zip(EDITS, g["edits"], strict=True):
            require(edit["factors"] == list(factors) and edit["ok"] and passed(edit), (prefix, i, factors))
            require(edit["params"] == [a*b for a, b in zip(dims, factors, strict=True)], (prefix, i))
            feature = "CONE" if spec["treatment"] == "chamfer" else "TORUS"
            require(edit["reference"]["kinds"] == {"PLANE": 6, "CYLINDER": 6 if spec["rounded"] else 2,
                                                    feature: 1}, (prefix, i))
            require(len(edit["rates"]) == 3 and edit["reference"]["error"] < 1e-9, (prefix, i))
            builds.append(edit)
        require(analytical(m["seeding"]) and valid(m["mesh"]), i)
        require(m["expected"] == g["edits"][0]["expected"] and abs(m["volume"]/m["target"]-1.) < .01, i)
        require(all(abs(a/b-1.) < .01 for a, b in zip(m["rates"], m["expected"], strict=True)), i)
        dirs = product((*NAMES, "mixed"), (1e-5, 5e-6))
        for (name, step), q in zip(dirs, m["probes"], strict=True):
            require(q["ok"] and q["name"] == name and q["step"] == step, i)
            require([e["sign"] for e in q["ends"]] == [1, -1], i)
            for e in q["ends"]:
                require(e["layout"] and e["signature"] and e["fresh"] and e["replay"]
                        and e["changed"] == 0 and max(e["position"], e["normal"]) < 1e-7, i)
            require(set(q["errors"]) == {"adjoint", "fresh_speed", "fresh_position", "fresh_normal",
                                         "frozen_speed", "frozen_position", "frozen_normal"}, i)
            require(max(q["errors"].values()) < 1e-6, i)
            pairs.append(q)
        for n, sample in zip(DENSITIES, d["samples"], strict=True):
            require(sample["segments"] == n and valid(sample["mesh"]), (i, n))
            densities.append(sample)
    imports = [(b[s], b["reference"]) for b in builds for s in ("direct", "retained")]
    print(prefix or "development", dict(builds=len(builds), steps=len(imports), directions=len(pairs),
          density=len(densities), volume=max(q["error"] for q, _ in imports),
          centroid=max(math.dist(q["centroid"], ref["centroid"]) for q, ref in imports),
          profile=max(q["profile_error"] for q, _ in imports),
          mesh=max(abs(b["mesh"]["signed_mm3"]/b["target"]-1) for b in builds),
          rates=[max(abs(b["rates"][k]/b["expected"][k]-1) for b in builds) for k in range(3)],
          directional=max(max(q["errors"].values()) for q in pairs)))


def contact(folder):
    counts = Counter()
    for (spec, gap), row in zip(product(cases(False), GAPS), read(folder, "contact")["rows"], strict=True):
        require(row["spec"] == dict(spec, second=[12.+gap, 7.]) and row["gap"] == gap, spec)
        step = row["step"]
        if gap < 1e-8:
            require("refusal" in step and "refusal" in row and "mesh" not in row, (spec, gap))
            counts["refused"] += 1
            continue
        require(step["valid"] and step["solids"] == 1 and step["profile_error"] < 1e-7
                and step["error"] < 1e-6 and valid(row["mesh"]) and analytical(row["seeding"]), (spec, gap))
        require(all(abs(a/b-1) < .01 for a, b in zip(row["rates"], row["expected"], strict=True)), spec)
        counts["built"] += 1
    print("contact", dict(counts))


def regression(folder):
    path = folder/"single"
    cohort(path, "geometry", "motion", single.cases())
    cohort(path, "displaced", "moved", single.displaced(811303))
    cohort(path, "reserved", "independent", single.displaced(821097))
    controls(path)


def recovery(folder):
    data = read(folder, "recovery-complete")
    specs = [s for s in cases(False) if s["order"] == "ABF"]
    for label, rows in ((48, data["rows"][::2]), (128, data["rows"][1::2]),
                        ("diagnostic", data["extrapolation"])):
        dimensions = []
        checks = []
        for spec, row in zip(specs, rows, strict=True):
            require(row["spec"] == spec, spec)
            if label != "diagnostic":
                require(row["segments"] == label and all(analytical(x["seeding"]) for x in row["steps"]), spec)
                require(max(map(abs, row["steps"][-1]["error"])) < 1e-8, spec)
            dims = [spec[k] for k in ("radius", "other", "size")]
            error = max(abs(x/t-1.) for x, t in zip(row["fitted"], dims, strict=True))
            dimensions.append(error)
            for step in ("fit", "edit"):
                q = row[step]
                require(q["valid"] and q["solids"] == 1 and q["profile_error"] < 1e-7
                        and q["center_error"] < 1e-5 and q["error"] < 1e-6, spec)
                checks.append(q)
        print("recovery", label, dict(worst=max(dimensions), dimension_pass=sum(e < 1e-4 for e in dimensions),
              volume=max(q["intended_volume_error"] for q in checks),
              center=max(q["intended_center_error"] for q in checks),
              step_pass=sum(q["intended_volume_error"] < 1e-6 and q["intended_center_error"] < 1e-5
                            for q in checks)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--development", action="store_true")
    args = parser.parse_args()
    histories(args.folder, False)
    contact(args.folder)
    if not args.development:
        histories(args.folder, True)
        regression(args.folder)
        recovery(args.folder)

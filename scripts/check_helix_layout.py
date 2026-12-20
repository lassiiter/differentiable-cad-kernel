"""Recheck helical cap layouts, ideal-grid comparisons and the operation survey."""

import argparse
from itertools import product
from pathlib import Path
import re
import random
from statistics import median

from check_bore_study import require
from check_helix_clearance import cases, motion, read, reserved, solids
from probe_helix_motion import expected
from probe_bore_rims import cases as rim_cases


def grids(folder, clear):
    base = read(folder, "base")["rows"]
    require(base == read(Path("docs/results/helix-clearance"), "planes")["rows"], "baseline")
    meshes = read(folder, "dev")["rows"]
    rows = read(folder, "grid")["rows"]
    diff = []
    for spec, row, old, new in zip(clear, rows, base, meshes, strict=True):
        require(row["spec"] == list(spec), spec)
        panels = 1+int(abs(spec[3])*8+.5)
        target, rates = expected((*spec, 6.))
        for q, (a, b) in zip(row["grids"], product((3, 6, 12), (3, 6, 8, 12, 18)), strict=True):
            require(q["section"] == 8*a and q["path"] == panels*b, spec)
            for name in ("fixed", "opposite", "section_alternate", "path_alternate"):
                z = q[name]
                errors = [z["volume"]/target-1.] + [
                    x/y-1. for x, y in zip(z["rates"], rates[:4], strict=True)]
                require(errors == z["relative"], name)
            if a == 6 and b in (6, 8):
                actual, ideal = (old, q["fixed"]) if b == 6 else (new, q["path_alternate"])
                require(actual["mesh"]["vertices"] == q["section"]*(q["path"]+1), spec)
                diff.append(abs(actual["volume"]/ideal["volume"]-1.))
                diff.extend(abs(x/y-1.) for x, y in zip(actual["rates"][:4], ideal["rates"], strict=True))
    print("ideal vs native", len(diff), "maximum relative difference", max(diff))
    require(max(diff) < 1e-5, "grid")
    for i, (a, b) in enumerate(product((3, 6, 12), (3, 6, 8, 12, 18))):
        for name in ("fixed", "opposite", "section_alternate", "path_alternate"):
            values = [row["grids"][i][name]["relative"] for row in rows]
            print(a, b, name, "worst", [max(map(abs, c)) for c in zip(*values, strict=True)])


def survey(folder):
    data = read(folder, "survey")
    ops = data["operations"]
    src = Path("crates/solidgrad-core/src/program.rs").read_text()
    variants = re.findall(r"^    (\w+) \{", src.split("pub enum NodeOp {")[1].split("\n}")[0], re.M)
    require(len(ops) == 28 and set(ops) == set(variants), "operation set")
    require(data["segments"] == 128 and data["frozen_steps"] == [1e-5, 5e-6], "settings")
    for name, row in ops.items():
        require(row["ok"] and row["step"]["valid"] and row["mesh"]["bad_directed_edges"] == 0, name)
        for key in ("step", "mesh"):
            require(all(row[key]["error"][k] <= limit for k, limit in data["limits"][key].items()), name)
        for key in ("frozen", "rebuilt", "occt"):
            require(row[key]["max_ratio"] <= 1. and not row[key]["failures"], name)
    roof = ops["BicubicBlock"]
    require(abs(roof["step"]["moments"][0]-1222.5) < 1e-8, "roof")
    require(abs(roof["autograd"][0]/7.5-1.) < .001, "roof derivative")
    print("operation survey", len(ops), "passed")
    sampled = read(folder, "sample")
    for key in ("segments", "steps", "frozen_steps", "limits", "observables", "units"):
        require(sampled[key] == data[key], key)
    require(sampled["seed"] == 807024, "variation seed")
    draw = random.Random(807024).uniform
    sequence = product(sorted(ops), (("lower", (.81, .93)), ("upper", (1.08, 1.20))))
    for q, (kind, (band, limits)) in zip(sampled["rows"], sequence, strict=True):
        value = ops[kind]["parameter"]*draw(*limits)
        require((q["kind"], q["band"], q["value"]) == (kind, band, value), (kind, band))
        row = q["result"]
        require(row["ok"] and row["parameter"] == value and row["step"]["valid"], q["kind"])
        require(row["mesh"]["bad_directed_edges"] == row["step"]["zero_vectors"] == 0, kind)
        for key in ("step", "mesh"):
            require(all(row[key]["error"][k] <= lim for k, lim in data["limits"][key].items()), kind)
        for key in ("frozen", "rebuilt", "occt"):
            require(row[key]["max_ratio"] <= 1. and not row[key]["failures"], kind)
    print("operation variations", len(sampled["rows"]), "passed")
    for key in ("frozen", "rebuilt", "occt"):
        ratios = sorted(q["result"][key]["max_ratio"] for q in sampled["rows"])
        print(key, "worst ratio per example, median p95 max", median(ratios), ratios[53], ratios[-1])


def rim_baseline(folder):
    rows = read(folder, "rims")["rows"]
    for spec, row in zip(rim_cases(), rows, strict=True):
        require(spec.items() <= row.items(), spec)
        occt, step = row["occt"], row["step"]
        require(occt["valid"] and occt["solids"] == 1 and occt["error"] < 1e-8, spec)
        if spec["treatment"] == "plain":
            require(step["valid"] and step["error"] < 1e-8 and row["valid"], spec)
        elif spec["rounded"]:
            require("targeted edge" in step["refusal"] and "targeted edge" in row["refusal"], spec)
        else:
            require(step["valid"] and step["error"] > 1e-6 and row["valid"], spec)
            require(step["kinds"] == {"PLANE": 1542, "CYLINDER": 1}, spec)
            require(abs(row["rates"][1]/row["slope"]-1.) > .01, spec)
    print("rim baseline", len(rows), "two controls, four wrong, four refused")


def timing(folder, clear):
    for label in ("old-time", "time"):
        data = read(folder, label)
        times = []
        for spec, row in zip(cases(), data["rows"], strict=True):
            require(row["spec"] == list(spec) and len(row["repeats"]) == 5, spec)
            if spec in clear:
                times.extend(row["repeats"])
            else:
                require(all("sections intersect" in r["reason"] for r in row["repeats"]), spec)
        print(label, len(times), "clear", data["peak_rss_kib"], "KiB")
        for key in ("vertices", "forward_ms", "build_ms", "capture_ms", "reverse_ms"):
            vals = sorted(q[key] for q in times)
            print(key, "median, p95, maximum", median(vals), vals[18], vals[-1])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--skip-time", action="store_true")
    args = parser.parse_args()
    folder = args.folder
    clear = solids(folder, "original", cases())
    require(len(clear) == 4 and len(solids(folder, "reserved", reserved())) == 6, "previous")
    draw = solids(folder, "layout", list(reserved(801483))[1::2])
    require(len(draw) == 6, "new cases")
    for label, specs in (("dev", clear), ("draw", draw)):
        edits, switches, pairs, comparable, failures = motion(folder, specs, label)
        require(edits == 24*len(specs) and switches == 0, label)
        require(comparable == pairs == 12*len(specs) and not any(failures.values()), label)
    grids(folder, clear)
    survey(folder)
    rim_baseline(folder)
    if not args.skip_time:
        timing(folder, clear)

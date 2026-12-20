"""Check near-edge through cuts, preserving the selected clearance on edit."""

import argparse
import hashlib
import importlib.metadata
import json
import math
from pathlib import Path
import random
import subprocess
import tempfile

import solidgrad._solidgrad
from probe_roof_clearance import inspect_mesh
from validate_roof_cuts import check

SIDES = ("right", "top", "left", "bottom")
SEED = 871623
CONFIRMATION = 364519


def cases(seed):
    if seed is not None:
        rng = random.Random(seed)
        for i in range(16):
            yield (SIDES[i % 4], 10 ** rng.uniform(math.log10(3e-5), math.log10(.5)),
                   [rng.uniform(6, 10), *(rng.uniform(-2, 2) for _ in range(4))],
                   rng.uniform(1.3, 2.2), rng.uniform(-1, 1),
                   rng.uniform(-55, 55), rng.uniform(-55, 55))
    else:
        for gap in (.5, .12, .03, .003, .00003, .000005):
            yield "right", gap, [8., 2., 2., 2., 2.], 2., 0., 0., 0.
        for side in SIDES[1:]:
            for gap in (.003, .00004):
                yield side, gap, [9., 1., -.5, 1.8, -1.2], 1.73, .6, 30., -25.


def evaluate(row, path):
    mesh = {"x": row["x"], "circle": row["circle"]}
    inspect_mesh(mesh)
    row["height"] = {k: mesh[k] for k in ("24", "48")}
    try:
        passed = check(row, path, row["side"])
    except Exception as exc:
        row["error"] = repr(exc)[:400]
        if row["refusal"]:
            errors = [row["error"], *(mesh[k].get("error", "") for k in ("24", "48"))]
            return all("CadBuildError" in e and "uncertified surface-surface" in e for e in errors)
        return False
    return (passed and not row["refusal"]
            and all("error" not in info and all(
                s["closed"] and s["bad"] == 0 and s["signed_mm3"] > 0 and
                s.get("same_signature", True) and s.get("same_indices", True)
                for s in info.values()) for info in row["height"].values()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--reserved", action="store_true")
    group.add_argument("--confirmation", action="store_true")
    args = parser.parse_args()
    seed = CONFIRMATION if args.confirmation else SEED if args.reserved else None
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  occt=importlib.metadata.version("cadquery-ocp"),
                  seed=seed, rows=[])
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        for i, (side, gap, stock, r, offset, rx, rz) in enumerate(cases(seed)):
            cx = {"right": 12-r-gap, "left": r+gap}.get(side, 6+offset)
            cy = {"top": 10-r-gap, "bottom": r+gap}.get(side, 5+offset)
            for circle in (False, True):
                row = dict(id=i, side=side, gap_mm=gap, circle=circle, refusal=gap < 1e-5,
                           x=[*stock, cx, cy, r, rx, rz])
                row["ok"] = evaluate(row, Path(tmp)/"cut.step")
                report["rows"].append(row)
                args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
                print(i, side, gap, circle, row["ok"], row.get("error", ""), flush=True)
    raise SystemExit(int(not all(r["ok"] for r in report["rows"])))

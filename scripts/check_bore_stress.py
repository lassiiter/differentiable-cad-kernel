"""Compare native meshes, f64 captures and STEP on unequal bore pairs."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess
import tempfile

import solidgrad._solidgrad
from probe_diagonal_mesh import cases
from probe_paired_native import valid
from probe_square_separation import probe
from validate_diagonal_bores import pair

SEED = 429831


def examples(data, reserved):
    if not reserved:
        for case in cases(data):
            if case["group"] == "stress":
                yield case
        return
    rng = random.Random(SEED)
    for i in range(16):
        radii = rng.uniform(1.8, 2.1), rng.uniform(.5, .7)
        angle = rng.uniform(35, 55)*(-1 if i%2 else 1)
        gap = math.exp(rng.uniform(math.log(2e-5), math.log(.1)))
        pose = [rng.uniform(-55, 55) for _ in range(2)]
        x = [8., *(rng.uniform(-2, 2) for _ in range(4)), *pair(gap, angle, radii), *pose]
        for reverse in (False, True):
            yield dict(group="independent", angle_deg=angle, gap_mm=gap, x=x, reverse=reverse)


def run(output, reserved, binary):
    from validate_paired_squares import model
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  native_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
                  seed=SEED if reserved else None, rows=[])
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        for case in examples(output.parent/"angles.json", reserved):
            x = case["x"]
            row = probe(x, "stress", Path(tmp)/"pair.step", "both", case["reverse"])
            row.update(case)
            p = model(x, row["reverse"], disk="both")
            data = subprocess.run([binary], input=json.dumps(dict(x=x, spec=p.spec_json))+"\n",
                                  text=True, capture_output=True, check=True)
            row["native"] = json.loads(data.stdout)
            row["ok"] = row.get("valid", False) and row.get("step", {}).get("ok", False) and valid(row["native"], False, True)
            report["rows"].append(row)
            output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
            print(len(report["rows"]), row["ok"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--reserved", action="store_true")
    parser.add_argument("--binary", type=Path, default=Path("target/release/examples/inspect_square_pair"))
    args = parser.parse_args()
    run(args.output, args.reserved, args.binary)

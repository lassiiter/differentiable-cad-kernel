"""Inspect both ordinary mesh entry points on the angular and thin web probes."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import subprocess

from probe_paired_native import valid
from validate_diagonal_bores import pair
from validate_paired_squares import model


def cases(angles):
    for i, row in enumerate(json.loads(angles.read_text())["rows"]):
        yield dict(group="angles", index=i, **{k: row[k] for k in ("x", "angle_deg", "gap_mm", "reverse")})
    for radii, gap, angle in itertools.product(((1.5, 1.25), (2., .6)), (2e-5, .001, .01, .1), range(15, 90, 15)):
        x = [8., 2., 2., 2., 2., *pair(gap, angle, radii), 24., -37.]
        yield dict(group="stress", angle_deg=angle, gap_mm=gap, x=x, reverse=False)


def run(output, angles, binary):
    rows = []
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(binary.read_bytes()).hexdigest(), rows=rows)
    for row in cases(angles):
        x = row["x"]
        p = model(x, row["reverse"], disk="both")
        try:
            data = subprocess.run([binary], input=json.dumps(dict(x=x, spec=p.spec_json))+"\n",
                                  text=True, capture_output=True, check=True)
            result = json.loads(data.stdout)
        except Exception as exc:
            result = dict(error=repr(exc)[:400])
        row.update(result=result, ok=valid(result, False, True))
        if not row["ok"]:
            print(row["group"], x[7], row["angle_deg"], row["gap_mm"], flush=True)
        rows.append(row)
        output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    for group in ("angles", "stress"):
        tested = [r for r in rows if r["group"] == group]
        print(group, sum(r["ok"] for r in tested), "/", len(tested))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--angles", type=Path)
    parser.add_argument("--binary", type=Path, default=Path("target/release/examples/inspect_square_pair"))
    args = parser.parse_args()
    run(args.output, args.angles or args.output.parent/"angles.json", args.binary)

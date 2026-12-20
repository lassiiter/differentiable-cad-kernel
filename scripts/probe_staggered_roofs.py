"""Compare STEP, ordinary meshes and frozen capture around the staggered bore refusals."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import subprocess
import tempfile

import solidgrad._solidgrad
from validate_base_anchors import placement
from validate_narrow_web import static
from validate_three_bores import model
from validate_staggered_motion import cases as placements, CONFIRMATION, SEED


def cases():
    for axis, station, sign in itertools.product((0, 1), range(15, 23), (-1, 1)):
        x = placement(axis, station)
        x[12-axis] += sign*1e-6
        yield dict(axis=axis, station=station, sign=sign, x=x, order=[0, 1, 2])


def captures(row):
    p = model(row["x"], row["order"])
    row["captures"] = []
    for n in (24, 48):
        try:
            handle = p.capture(row["x"], circle_segments=n)
            q = dict(segments=n, vertices=handle.num_vertices, triangles=handle.num_triangles)
        except Exception as exc:
            q = dict(segments=n, error=repr(exc)[:300])
        row["captures"].append(q)
    return all("error" not in q for q in row["captures"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--binary", type=Path, default=Path("target/release/examples/inspect_square_pair"))
    parser.add_argument("--captures", action="store_true")
    sample = parser.add_mutually_exclusive_group()
    sample.add_argument("--reserved", action="store_true")
    sample.add_argument("--confirmation", action="store_true")
    args = parser.parse_args()
    seed = CONFIRMATION if args.confirmation else SEED if args.reserved else None
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  binary_hash=None if args.captures else hashlib.sha256(args.binary.read_bytes()).hexdigest(), rows=[])
    if seed is not None:
        report["seed"] = seed
    with tempfile.TemporaryDirectory() as tmp:
        for row in placements(True, seed) if seed is not None else cases():
            row["ok"] = captures(row) if args.captures else static(row, args.binary, Path(tmp)/"bore.step")
            report["rows"].append(row)
            args.output.write_text(json.dumps(report, allow_nan=False, indent=2)+"\n")
            if not row["ok"]:
                print(row["x"][11:14], row.get("step_ok"), row.get("native_error", ""), flush=True)
    raise SystemExit(int(not all(r["ok"] for r in report["rows"])))

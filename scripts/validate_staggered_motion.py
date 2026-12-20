"""Count every attempted edit and derivative direction on staggered three-bore roofs."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import random
import subprocess

import solidgrad._solidgrad
from probe_three_bore_replay import edits
from validate_base_anchors import placement
from validate_divider import motion, pair

SEED = 517249
CONFIRMATION = 870413


def cases(reserved=False, seed=SEED):
    rng = random.Random(seed) if reserved else None
    for i in range(16):
        if reserved:
            axis = i % 2
            x = pair(axis, rng.uniform(.002, .03), 0.)
            x[12-axis] += rng.uniform(.70, 1.15)
        else:
            axis = i//8
            x = placement(axis, 15+i%8)
        yield dict(id=i, axis=axis, x=x, order=[0, 1, 2])


def evaluate(row):
    try:
        row["edits"] = list(edits(row, row["segments"]))
    except Exception as exc:
        row["edit_error"] = repr(exc)[:400]
    try:
        row["motion"] = motion(row, row["segments"])
    except Exception as exc:
        row["motion_error"] = repr(exc)[:400]
    return (len(row.get("edits", [])) == 12 and all(e["ok"] for e in row["edits"])
            and row.get("motion", {}).get("ok", False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    sample = parser.add_mutually_exclusive_group()
    sample.add_argument("--reserved", action="store_true")
    sample.add_argument("--confirmation", action="store_true")
    args = parser.parse_args()
    seed = CONFIRMATION if args.confirmation else SEED if args.reserved else None
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  seed=seed, rows=[])
    for case, n in itertools.product(cases(seed is not None, seed), (24, 48)):
        row = dict(**case, segments=n)
        row["ok"] = evaluate(row)
        report["rows"].append(row)
        args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
        print(row["id"], n, row["ok"], sum(e["ok"] for e in row.get("edits", [])),
              sum(e["ok"] for e in row.get("motion", {}).get("probes", [])), flush=True)
    raise SystemExit(int(not all(r["ok"] for r in report["rows"])))

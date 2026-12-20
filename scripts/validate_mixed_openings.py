"""Evaluate square and disk cuts independently of position and operation order."""

import argparse
import hashlib
import importlib.metadata
import itertools
import json
from pathlib import Path
import resource
import subprocess
import tempfile

import solidgrad._solidgrad
from validate_paired_squares import cases, check

SEED = 709251
BORE_SEED = 391627


def run(output, reserved, bores=False, generator=cases, seed=None, evaluate=check):
    if seed is None:
        seed = BORE_SEED if bores else SEED
    layouts = ("both",) if bores else (0, 1)
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  occt=importlib.metadata.version("cadquery-ocp"), seed=seed if reserved else None, rows=[])
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        for i, x in enumerate(generator(reserved, seed)):
            for disk, reverse in itertools.product(layouts, (False, True)):
                row = dict(id=i, disk=disk, reverse=reverse, x=x, ok=False)
                try:
                    row["ok"] = evaluate(row, Path(tmp)/"pair.step")
                except Exception as exc:
                    row["error"] = repr(exc)[:500]
                report["rows"].append(row)
                report["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
                print(i, disk, reverse, row["ok"], row.get("error", ""), flush=True)
    return len(report["rows"]) == len(layouts)*(32 if reserved else 6) and all(r["ok"] for r in report["rows"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--reserved", action="store_true")
    parser.add_argument("--bores", action="store_true")
    args = parser.parse_args()
    raise SystemExit(int(not run(args.output, args.reserved, args.bores)))

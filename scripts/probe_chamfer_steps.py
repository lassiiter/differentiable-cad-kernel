"""Separate failures in the nominal box from failures at the derivative samples."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import solidgrad._solidgrad
from probe_box_blends import model, PARAMETERS, SIZE


def evaluate(scope, d):
    p = model("chamfer", scope, d)
    row = dict(scope=scope, size_mm=d, trials=[])
    for h in (0., 1e-6, -1e-6, 5e-6, -5e-6):
        trial = dict(delta_mm=h, ok=False)
        row["trials"].append(trial)
        try:
            plan = p.capture([d+h], circle_segments=24, retain_for_grad=False)
            trial.update(ok=True, triangles=len(plan.triangles_u32_bytes())//12)
        except Exception as exc:
            trial["error"] = repr(exc)[:400]
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  dimensions_mm=SIZE, rows=[])
    for scope in ("one", "vertical", "all"):
        for size in PARAMETERS:
            row = evaluate(scope, size)
            report["rows"].append(row)
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
            print(scope, size, [q["ok"] for q in row["trials"]], flush=True)
    raise SystemExit(int(not all(q["ok"] for r in report["rows"] for q in r["trials"])))

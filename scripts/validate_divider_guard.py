"""Run one Adam step on each crossing and a control at the other resolution."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import solidgrad._solidgrad
from validate_mesh_guard import evaluate
from validate_three_bores import model


def inputs(path):
    cases = json.loads(path.read_text())["rows"]
    for case in cases:
        for e in case["edits"]:
            if e["ok"]:
                continue
            for n in (24, 48):
                for guarded in (False, True):
                    yield dict(id=case["id"], x=case["x"], order=case["order"], guarded=guarded, segments=n,
                               crossing=n == case["segments"], param=e["parameter"], delta=e["step_mm"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("input", type=Path)
    parser.add_argument("--crossings-only", action="store_true", help="Do not add opposite-resolution controls")
    parser.add_argument("--expect-stable", action="store_true")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  source_sha256=hashlib.sha256(args.input.read_bytes()).hexdigest(), rows=[])
    for r in inputs(args.input):
        if args.crossings_only and not r["crossing"]:
            continue
        try:
            p = model(r["x"], r["order"])
            ok = evaluate(r, r["guarded"], program=p, segments=r["segments"])
            if args.expect_stable:
                r["ok"] = ok and r["full_aligned"] and r["final_aligned"] and all(r["calls"]) and r["backtracks"] == 0
            else:
                r["ok"] = ok and r["full_aligned"] != r["crossing"]
        except Exception as exc:
            r.update(ok=False, error=repr(exc)[:360])
        report["rows"].append(r)
        args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
        print(r["id"], r["segments"], r["guarded"], r["ok"], r.get("backtracks"), flush=True)
    raise SystemExit(int(not report["rows"] or not all(r["ok"] for r in report["rows"])))

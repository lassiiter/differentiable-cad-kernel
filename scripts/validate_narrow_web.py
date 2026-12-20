"""Fixed spacing sweep and independent confirmation for the moving divider."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

import cadquery as cq

import solidgrad._solidgrad
from inspect_three_bores import check
from probe_three_bore_replay import edits
from validate_divider import cases, pair
from validate_spline_exchange import compare
from validate_three_bores import model, reference


def sweep():
    for axis in range(2):
        for i in range(13):
            gap = 2e-5 * 10**(i / 12)
            for j, shift in enumerate((-.06, 0., .06)):
                yield dict(id=axis*39 + i*3 + j, x=pair(axis, gap, shift), axis=axis,
                           shift=shift, gap=gap, order=[0, 1, 2])


def static(row, binary, path):
    try:
        row["native_ok"] = check(row, binary)
    except Exception as exc:
        row.update(native_ok=False, native_error=repr(exc)[:400])
    try:
        x = row["x"]
        step = model(x, row["order"]).export_step(x, path)
        row["step"] = result = compare(step, *reference(x))
        shape = cq.importers.importStep(str(step)).val()
        result["inner_loops"] = sorted(len(f.innerWires()) for f in shape.Faces() if f.innerWires())
        row["step_ok"] = result["ok"] and result["inner_loops"] == [3, 3]
    except Exception as exc:
        row.update(step_ok=False, step_error=repr(exc)[:400])
    return row["native_ok"] and row["step_ok"]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--mode", choices=("sweep", "static", "independent", "base", "extra"), default="sweep")
    parser.add_argument("--binary", type=Path, default=Path("target/release/examples/inspect_square_pair"))
    args = parser.parse_args()
    seed = {"independent": 295817, "base": 839167, "extra": 638021}.get(args.mode)
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=digest(solidgrad._solidgrad.__file__), mode=args.mode, seed=seed, rows=[])
    if args.mode == "static":
        report["binary_hash"] = digest(args.binary)
    if args.output.exists():
        prior = json.loads(args.output.read_text())
        if dict(prior, rows=[]) != report:
            raise ValueError("Different build or protocol, use a new path")
        report = prior
    rows = report["rows"]
    with tempfile.TemporaryDirectory() as tmp:
        for case in cases(True, seed) if seed else sweep():
            for n in (None,) if args.mode == "static" else (24, 48):
                slot = case["id"] if n is None else 2*case["id"] + int(n == 48)
                row = dict(**case, segments=n)
                if slot < len(rows):
                    if any(rows[slot][k] != v for k, v in row.items()):
                        raise ValueError("Changed inputs")
                    continue
                try:
                    if n is None:
                        row["ok"] = static(row, args.binary, Path(tmp)/"web.step")
                    else:
                        row["edits"] = list(edits(case, n))
                        row["ok"] = len(row["edits"]) == 12 and all(e["ok"] for e in row["edits"])
                except Exception as exc:
                    row.update(ok=False, error=repr(exc)[:400])
                rows.append(row)
                part = args.output.with_suffix(".tmp")
                part.write_text(json.dumps(report, allow_nan=False, indent=2)+"\n")
                part.replace(args.output)
                print(row["id"], n, row["ok"], row.get("error", ""), flush=True)
    expected = {"static": 78, "sweep": 156, "independent": 32, "base": 32, "extra": 32}
    raise SystemExit(int(len(rows) != expected[args.mode] or not all(r["ok"] for r in rows)))

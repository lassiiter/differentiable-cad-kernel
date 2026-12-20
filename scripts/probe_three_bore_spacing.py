"""Record exact exchange, ordinary mesh and frozen coverage for nearby holes."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

import solidgrad._solidgrad
from inspect_three_bores import check
from validate_spline_exchange import compare
from validate_three_bores import model, reference, stocks


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--binary", type=Path, default=Path("target/release/examples/inspect_square_pair"))
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  native_sha256=hashlib.sha256(args.binary.read_bytes()).hexdigest(), rows=[])
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        for cx, cy in [(9., 3.), (5.2, 5.2), (6.00002, 3.), (6.01, 3.), (6.21, 3.),
                       (6.02, 3.1), (5.6, 4.8), (6.13, 3.)]:
            x = list(stocks(False))[1]
            x[8:10] = [9., 7.]
            x[11:13] = [cx, cy]
            row = dict(x=x, order=[0, 1, 2])
            try:
                p = model(x, row["order"])
                step = p.export_step(x, Path(tmp)/"bores.step")
                row["exchange"] = compare(step, *reference(x))
            except Exception as exc:
                row["exchange"] = dict(ok=False, error=repr(exc)[:400])
            row["ok"] = check(row, args.binary) and row["exchange"]["ok"]
            report["rows"].append(row)
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in report["rows"])))

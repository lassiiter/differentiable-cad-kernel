"""Measure where a four-bore pattern first needs shared grid windows."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import subprocess
import tempfile

import solidgrad._solidgrad
from probe_bore_arrays import model, screen
from validate_bore_arrays import native


def cases():
    for axis, gap, shift in itertools.product((0, 1), (1., .5, .2, .01, .00002), (0., .08)):
        x = [8., 2., 2., 2., 2.]
        for i, j in itertools.product((-1, 1), repeat=2):
            center = [6.+3.*i, 5.+2.5*j]
            center[axis] = (6., 5.)[axis]+shift+(i, j)[axis]*(1.5+gap)/2
            x.extend([*center, .75])
        yield dict(axis=axis, gap=gap, shift=shift, x=[*x, 0., 0.], order=list(range(4)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--binary", type=Path, default=Path("target/release/examples/inspect_square_pair"))
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  native_sha256=hashlib.sha256(args.binary.read_bytes()).hexdigest(), rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for i, row in enumerate(cases()):
            row["capture_ok"] = screen(row, Path(tmp)/f"{i}.step")
            try:
                row["native_ok"] = native(row, model(row["x"], row["order"]), args.binary)
            except Exception as exc:
                row.update(native_ok=False, native_error=repr(exc)[:300])
            row["ok"] = row["capture_ok"] and row["native_ok"]
            report["rows"].append(row)
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
            print(i, row["axis"], row["gap"], row["shift"], row["step"]["ok"],
                  row["24"]["ok"], row["48"]["ok"], flush=True)
    raise SystemExit(int(not all(r["ok"] for r in report["rows"])))

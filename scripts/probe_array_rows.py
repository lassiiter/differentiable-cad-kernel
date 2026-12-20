"""Three separated pairs of bores requiring independent portions of a grid line."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import subprocess
import tempfile

import solidgrad._solidgrad
from probe_bore_arrays import model, screen
from validate_bore_arrays import native, RESOLUTIONS


def cases():
    for axis, gap, moved in itertools.product((0, 1), (.5, .2, .01, .00002), (False, True)):
        x = [8., 1., -.5, 1.8, -1.2]
        for pair in range(3):
            mid = (6., 5.)[axis] + (.06*(pair-1) if moved else 0.)
            for sign in (-1., 1.):
                q = [0., 0.]
                q[axis] = mid + sign*(1.5+gap)/2
                q[1-axis] = (10., 12.)[axis]*(pair+.5)/3
                x.extend([*q, .75])
        x.extend([27., -31.] if moved else [0., 0.])
        order = [5, 2, 0, 3, 4, 1] if moved else list(range(6))
        yield dict(axis=axis, gap=gap, shifted=moved, x=x, order=order)


def ordinary(r):
    return all(q["segments"] == n and q["paired"] and q["same_buffers"] and q["complete"]
               and q["min_cos"] > 0 and q["faces"] == 12 and q["shared"] == 6*384+4*n
               and q["min_area_mm2"] > 0 and q["disagree"] == 0
               for q, n in zip(r["result"]["rows"], RESOLUTIONS, strict=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--binary", type=Path, default=Path("target/release/examples/inspect_square_pair"))
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  native_sha256=hashlib.sha256(args.binary.read_bytes()).hexdigest(), rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for i, case in enumerate(cases()):
            row = dict(**case, ok=False)
            try:
                row["capture_ok"] = screen(row, Path(tmp)/f"{i}.step")
                seeded = native(row, model(row["x"], row["order"]), args.binary)
                row["ordinary_ok"] = ordinary(row)
                row["ok"] = row["capture_ok"] and seeded
            except Exception as exc:
                row["error"] = repr(exc)[:400]
            report["rows"].append(row)
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
            print(i, row.get("ordinary_ok"), row["ok"], row.get("error", ""), flush=True)
    raise SystemExit(int(not all(r["ok"] for r in report["rows"])))

"""Material motion through a drill and a subsequent rigid placement."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import solidgrad as dc
import solidgrad._solidgrad
from validate_bore_arrays import motion


def part(scope, x, shift=None):
    m = dc.Model()
    sx, sy, sz, r, b, u, v, pitch, yaw = [m.param(f"x{i}", z) for i, z in enumerate(x)]
    stock = m.cube(sx, sy, sz)
    if scope == "one":
        stock = stock.fillet_edges(r, near=(0., 0., 4.))
    elif scope == "vertical":
        stock = stock.fillet_edges(r, direction=(0., 0., 1.))
    else:
        stock = stock.fillet(r)
    tool = m.cylinder(b, sz+2., segments=48).translate(u, v, -1.)
    result = stock.difference(tool).rotate(pitch, 0., 0.).rotate(0., 0., yaw)
    if shift is not None:
        result = result.translate(*shift)
    return m.compile(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=[])
    for scope in ("one", "vertical", "all"):
        x = [12., 10., 8., 1.25, 1.5, 6.2, 5., 0., 0.]
        row = dict(scope=scope, x=x, segments=48, ok=False)
        try:
            row["ok"] = motion(row, part(scope, x), 48, indices=range(9), check_rounding=True)
        except Exception as exc:
            row["error"] = repr(exc)[:480]
        data["rows"].append(row)
        args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
        print(scope, row["ok"], row.get("error", ""), flush=True)
    raise SystemExit(int(not all(r["ok"] for r in data["rows"])))

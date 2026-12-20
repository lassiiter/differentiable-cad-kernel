"""Separate physical clearance from axis-aligned box clearance for two bores."""

import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path
import subprocess
import tempfile

import solidgrad._solidgrad
from probe_square_separation import probe
from validate_paired_squares import cases


def run(output):
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=[])
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        for gap, angle, reverse in itertools.product((.1, .5, 1.25), range(0, 91, 15), (False, True)):
            x = list(cases(False))[1]
            radii = x[7]+x[10]
            t = math.radians(angle)
            dx, dy = (radii+gap)*math.cos(t), (radii+gap)*math.sin(t)
            x[5:7] = [6-dx/2, 5-dy/2]
            x[8:10] = [6+dx/2, 5+dy/2]
            row = probe(x, "angle", Path(tmp)/"pair.step", "both", reverse)
            row.update(gap_mm=gap, angle_deg=angle, box_gap_mm=max(dx, dy)-radii)
            row["solid"] = row.get("step", {}).get("ok", False)
            row["mesh"] = row.get("valid", False)
            row["refused"] = all("uncertified" in row.get(k, "") for k in ("build_error", "step_error"))
            report["rows"].append(row)
            output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
            print(gap, angle, reverse, row["solid"], row["mesh"], row["refused"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    run(parser.parse_args().output)

"""Compare fresh layouts after editing each center or radius on extra two-bore stocks."""

import argparse
import hashlib
import json
import math
import random
from pathlib import Path
import subprocess

import solidgrad._solidgrad
from validate_bore_correspondence import layouts
from validate_diagonal_bores import pair
from validate_paired_squares import model


def cases(first, count, oblique):
    for seed in range(first, first+count):
        rng = random.Random(seed+1000000)
        for i, x in enumerate(layouts(True, seed)):
            if oblique:
                radii = x[7], x[10]
                gap = math.dist(x[5:7], x[8:10])-sum(radii)
                angle = (-1 if i % 2 else 1)*rng.uniform(32., 58.)
                x[5:11] = pair(gap, angle, radii)
            yield seed, i, x


def run(output, first, count, oblique):
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  first=first, count=count, oblique=oblique, rows=[])
    for seed, i, x in cases(first, count, oblique):
        p = model(x, reverse=bool(i % 2), disk="both")
        base = p.capture(x, circle_segments=24)
        f, a = base.triangles_u32_bytes(), base.attr_triangles_u32_bytes()
        row = dict(seed=seed, id=i, x=x, reverse=bool(i % 2), passed=0, failures=[])
        for param in range(5, 11):
            for delta in (-1e-5, 1e-5):
                y = x.copy()
                y[param] += delta
                try:
                    other = p.capture(y, circle_segments=24)
                    faces = f == other.triangles_u32_bytes()
                    attrs = a == other.attr_triangles_u32_bytes()
                    if faces and attrs:
                        row["passed"] += 1
                    else:
                        row["failures"].append(dict(param=param, delta=delta, faces=faces, attrs=attrs))
                except Exception as exc:
                    row["failures"].append(dict(param=param, delta=delta, error=repr(exc)[:400]))
        report["rows"].append(row)
        if row["failures"]:
            print(seed, i, row["passed"], row["failures"][0], flush=True)
        if i != 15:
            continue
        output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
        print(seed, sum(r["passed"] for r in report["rows"]), "of", 12*len(report["rows"]), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--first", type=int, default=704000)
    parser.add_argument("--count", type=int, default=16)
    parser.add_argument("--oblique", action="store_true")
    args = parser.parse_args()
    run(args.output, args.first, args.count, args.oblique)

"""Compare fresh layouts after editing each center or radius on extra two-bore stocks."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import dcad._dcad
from validate_bore_correspondence import layouts
from validate_paired_squares import model


def run(output, first, count):
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(dcad._dcad.__file__).read_bytes()).hexdigest(),
                  first=first, count=count, rows=[])
    for seed in range(first, first+count):
        for i, x in enumerate(layouts(True, seed)):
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
        output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
        print(seed, sum(r["passed"] for r in report["rows"]), "of", 12*len(report["rows"]), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--first", type=int, default=704000)
    parser.add_argument("--count", type=int, default=16)
    args = parser.parse_args()
    run(args.output, args.first, args.count)

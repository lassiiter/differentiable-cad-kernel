"""Isolated CPU cost with a third tool, preserving stock, pose and first two cuts."""

import argparse
import hashlib
import json
from pathlib import Path
import resource
import subprocess

import solidgrad._solidgrad
from profile_bicubic_block import profile
from validate_paired_squares import model as pair
from validate_three_bores import model, stocks


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--cuts", type=int, choices=(2, 3), required=True)
    args = parser.parse_args()
    x = list(stocks(False))[-1]
    if args.cuts == 2:
        x = x[:11]+x[-2:]
    rows = []
    for n in (24, 48):
        if args.cuts == 2:
            rows.append(profile(x, n, lambda u: pair(u, disk="both")))
        else:
            rows.append(profile(x, n, lambda u: model(u, (0, 1, 2))))
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  rows=rows, cuts=args.cuts, peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")

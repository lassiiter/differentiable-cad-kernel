"""Measure CPU time on one- and two-hole captures at identical grid resolutions."""

import argparse
from functools import partial
import hashlib
import json
from pathlib import Path
import resource
import subprocess

import solidgrad._solidgrad
from profile_bicubic_block import profile
from validate_paired_squares import cases, model
from validate_roof_cuts import model as one_cut


def run(output, mixed, bores, diagonal=False, narrow=False):
    x = list(cases(False))[-1]
    if narrow:
        from validate_bore_correspondence import layouts
        x = list(layouts(False, None))[1]
        bores = True
    if diagonal:
        from validate_diagonal_bores import layouts
        x = list(layouts(False, None))[-1]
        bores = True
    rows = []
    for n in (24, 48):
        if mixed or bores:
            disk = "both" if bores else 0
            for reverse in (False, True):
                rows.append(dict(cuts=2, disk=disk, reverse=reverse,
                                 **profile(x, n, partial(model, disk=disk, reverse=reverse))))
            continue
        rows.append(dict(cuts=1, **profile(x[:8]+x[-2:], n, lambda y: one_cut(y, False))))
        rows.append(dict(cuts=2, **profile(x, n, model)))
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  rows=rows, peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--mixed", action="store_true")
    mode.add_argument("--bores", action="store_true")
    mode.add_argument("--diagonal", action="store_true")
    mode.add_argument("--narrow", action="store_true")
    args = parser.parse_args()
    run(args.output, args.mixed, args.bores, args.diagonal, args.narrow)

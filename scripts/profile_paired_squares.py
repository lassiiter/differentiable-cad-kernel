"""Measure CPU time on one- and two-hole captures at identical grid resolutions."""

import argparse
import hashlib
import json
from pathlib import Path
import resource
import subprocess

import dcad._dcad
from profile_bicubic_block import profile
from validate_paired_squares import cases, model
from validate_roof_cuts import model as one_cut


def run(output):
    x = list(cases(False))[-1]
    rows = []
    for n in (24, 48):
        rows.append(dict(cuts=1, **profile(x[:8]+x[-2:], n, lambda y: one_cut(y, False))))
        rows.append(dict(cuts=2, **profile(x, n, model)))
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(dcad._dcad.__file__).read_bytes()).hexdigest(),
                  rows=rows, peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    run(parser.parse_args().output)

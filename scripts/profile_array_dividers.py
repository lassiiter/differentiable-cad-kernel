"""Measure a six-bore array with separate windows or three moving dividers."""

import argparse
import hashlib
import json
from pathlib import Path
import resource
import subprocess

import solidgrad._solidgrad
from probe_array_rows import cases
from probe_bore_arrays import model
from profile_bicubic_block import profile


def case(close):
    return next(r for r in cases() if r["shifted"] and r["axis"] == 0
                and r["gap"] == (.00002 if close else .5))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--close", action="store_true")
    args = parser.parse_args()
    stock = case(args.close)
    samples = [profile(stock["x"], n, lambda x: model(x, stock["order"])) for n in (24, 48)]
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  stock=stock, samples=samples, peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")

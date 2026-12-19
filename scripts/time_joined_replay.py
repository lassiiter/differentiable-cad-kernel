"""Pin one Rust worker per case, measuring guarded replay and fresh construction."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess

from probe_joined_phase import cases


def inputs():
    for row in cases():
        if row["angle"] == 1.875:
            yield row


def measure(path, row):
    x = row["x"]
    trial = [[x[4]+5e-6, x[5], x[6]], x[9:12]]
    # Two identical edits, one in each order, followed by the base reset.
    request = json.dumps(dict(**row, path="", trials=[trial, trial]))
    blocks = []
    with subprocess.Popen([path.resolve()], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True) as p:
        for _ in range(8):
            print(request, file=p.stdin, flush=True)
            blocks.append(json.loads(p.stdout.readline()))
        status = Path(f"/proc/{p.pid}/status").read_text().splitlines()
        peak = next(int(s.split()[1]) for s in status if s.startswith("VmHWM:"))
        p.stdin.close()
        if p.wait():
            raise RuntimeError("worker failed")
    return dict(**row, blocks=blocks, peak_kib=peak)


def run(path, output):
    cpu = min(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {cpu})
    data = dict(cpu=cpu, revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                rows=[measure(path, row) for row in inputs()])
    output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.binary, args.output)

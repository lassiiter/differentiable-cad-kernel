"""Interleave the previous replay and guarded linearization on a single CPU."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess

from time_joined_replay import inputs
from validate_joined_gradients import edit, request


def peak(proc):
    lines = Path(f"/proc/{proc.pid}/status").read_text().splitlines()
    return next(int(s.split()[1]) for s in lines if s.startswith("VmHWM:"))


def measure(paths, row, derivative=request):
    x = edit(row)
    tools = [x[4:7], x[9:12]]
    payload = json.dumps(dict(**row, path="", trials=[tools]))
    blocks = []
    cfg = dict(stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True)
    with (subprocess.Popen([paths[0].resolve()], **cfg) as old,
          subprocess.Popen([paths[1].resolve()], **cfg) as current):
        for i in range(8):
            block = {}
            for name, worker in (("old", old), ("new", current))[::(-1 if i % 2 else 1)]:
                print(payload, file=worker.stdin, flush=True)
                block[name] = json.loads(worker.stdout.readline())
            block["gradient"] = derivative(row, current, timing=True)
            blocks.append(block)
        peaks = [peak(p) for p in (old, current)]
        for p in (old, current):
            p.stdin.close()
            if p.wait():
                raise RuntimeError("timing worker failed")
    return dict(**row, blocks=blocks, peak_kib=peaks)


def run(paths, output, derivative=request):
    cpu = min(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {cpu})
    data = dict(cpu=cpu, revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                binaries=[hashlib.sha256(path.read_bytes()).hexdigest() for path in paths],
                rows=[measure(paths, row, derivative) for row in inputs()])
    output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("baseline", type=Path)
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--placement", action="store_true")
    args = parser.parse_args()
    derivative = request
    if args.placement:
        from validate_joined_placement import request as derivative
    run([args.baseline, args.binary], args.output, derivative)

"""Time identical borrowed work on both revisions and the owned path separately."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess

from time_joined_gradients import peak
from time_joined_replay import inputs
from validate_joined_capture import request as capture
from validate_joined_stock_motion import request as borrowed


def measure(paths, case):
    cfg = dict(stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True)
    blocks = []
    with (subprocess.Popen([paths[0].resolve()], **cfg) as old,
          subprocess.Popen([paths[1].resolve()], **cfg) as current):
        for i in range(8):
            block = {}
            for name, worker in (("old", old), ("new", current))[::(-1 if i % 2 else 1)]:
                block[name] = borrowed(case, worker, timing=True)
            block["owned"] = capture(case, current, timing=True)
            blocks.append(block)
        peaks = [peak(p) for p in (old, current)]
        for p in (old, current):
            p.stdin.close()
            if p.wait():
                raise RuntimeError("timed worker failed")
    return dict(**case, blocks=blocks, peak_kib=peaks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("previous", type=Path)
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    paths = [args.previous, args.binary]
    cpu = min(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {cpu})
    data = dict(cpu=cpu, revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                binaries=[hashlib.sha256(p.read_bytes()).hexdigest() for p in paths],
                rows=[measure(paths, case) for case in inputs()])
    args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")

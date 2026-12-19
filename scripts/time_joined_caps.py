"""Paired mesh generation times with a single active worker on one CPU."""

import argparse
import hashlib
import json
import os
from pathlib import Path
from statistics import median
import subprocess

from validate_joined_bores import programs


def measure(workers, row):
    payload = json.dumps(dict(**row, read_back=True, check_mesh=True, path=""))
    trials = []
    for i in range(6):
        # Two warmup pairs, then four paired measurements in balanced order.
        order = [0, 1] if i in (0, 2, 5) else [1, 0]
        item = dict(order=order)
        for j in order:
            worker = workers[j]
            print(payload, file=worker.stdin, flush=True)
            data = json.loads(worker.stdout.readline())
            item[("old", "new")[j]] = [data[n]["checks"]["mesh_us"] for n in ("24", "48")]
        trials.append(item)
    return trials


def outliers(data):
    for row in data["rows"]:
        for j in range(2):
            a, b = (median(t[k][j] for t in row["trials"][2:]) for k in ("old", "new"))
            if b/a > 1.1:
                yield {k: v for k, v in row.items() if k != "trials"}
                break


def run(paths, output, recheck=None):
    cpu = min(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {cpu})
    meta = dict(cpu=cpu, revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                binaries=[hashlib.sha256(p.read_bytes()).hexdigest() for p in paths])
    rows = []
    inputs = (r for r in programs() if r["gap"] < 0)
    if recheck:
        prior = json.loads(recheck.read_bytes())
        if prior["binaries"] != meta["binaries"]:
            raise ValueError("changed binaries")
        inputs = outliers(prior)
        meta["source"] = hashlib.sha256(recheck.read_bytes()).hexdigest()
    if output.exists():
        prev = json.loads(output.read_bytes())
        rows = prev.pop("rows")
        if prev != meta:
            raise ValueError("changed binary, CPU or checkout")
    cfg = dict(stdout=subprocess.PIPE, stdin=subprocess.PIPE, text=True)
    with (subprocess.Popen([paths[0].resolve()], **cfg) as before,
          subprocess.Popen([paths[1].resolve()], **cfg) as after):
        for i, row in enumerate(inputs):
            if i < len(rows):
                if any(v != rows[i][k] for k, v in row.items()):
                    raise ValueError("changed program")
                continue
            if recheck:
                row["blocks"] = [measure([before, after], row) for _ in range(5)]
            else:
                row["trials"] = measure([before, after], row)
            rows.append(row)
            tmp = output.with_suffix(".tmp")
            tmp.write_text(json.dumps(dict(**meta, rows=rows), allow_nan=False, separators=(",", ":"))+"\n")
            tmp.replace(output)
            print(i, flush=True)
        for p in (before, after):
            p.stdin.close()
            if p.wait():
                raise RuntimeError("mesh timing worker failed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--recheck", type=Path)
    args = parser.parse_args()
    run([args.baseline, args.candidate], args.output, args.recheck)

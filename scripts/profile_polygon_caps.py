"""Compare matched captures, replays and derivatives in two persistent workers."""

import argparse
from contextlib import ExitStack
import hashlib
import json
import os
from pathlib import Path
from statistics import median
import subprocess
import sys


def worker():
    import dcad._dcad
    from profile_bicubic_block import profile
    from validate_polygon_extrusion import cases, model

    fixtures = list(cases(False))
    print(hashlib.sha256(Path(dcad._dcad.__file__).read_bytes()).hexdigest(), flush=True)
    for line in sys.stdin:
        case = fixtures[int(line)]
        stats = profile(case["x"], 32, lambda _: model(case))
        print(json.dumps(stats, allow_nan=False), flush=True)


def compare(output, previous):
    result = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(), rows=[])
    with ExitStack() as stack:
        workers = {}
        for name, env in (("old", dict(os.environ, PYTHONPATH=str(previous.resolve()))), ("new", os.environ)):
            proc = stack.enter_context(subprocess.Popen([sys.executable, __file__, "--worker"], text=True,
                                                        stdin=subprocess.PIPE, stdout=subprocess.PIPE, env=env))
            result[name] = proc.stdout.readline().strip()
            workers[name] = proc
        if result["old"] == result["new"]:
            raise ValueError("identical extensions")
        for batch in range(12):
            for j, ident in enumerate((14, 18, 20)):
                row = dict(batch=batch, id=ident)
                order = list(workers)
                if (batch+j) % 2:
                    order.reverse()
                for name in order:
                    proc = workers[name]
                    print(ident, file=proc.stdin, flush=True)
                    row[name] = json.loads(proc.stdout.readline())
                if row["old"]["x"] != row["new"]["x"]:
                    raise ValueError("mismatched programs")
                result["rows"].append(row)
                output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    summarize(result)


def summarize(result):
    for ident in (14, 18, 20):
        rows = [r for r in result["rows"] if r["id"] == ident]
        if [r["batch"] for r in rows] != list(range(12)):
            raise ValueError("incomplete batches")
        for stage in ("build_step", "capture", "replay", "normals", "velocity", "reverse"):
            a, b = [[median(r[name]["ms"][stage]["warm"]) for r in rows] for name in ("old", "new")]
            ratios = [y/x for x, y in zip(a, b, strict=True)]
            print(ident, stage, median(a), median(b), median(ratios), min(ratios), max(ratios))


if __name__ == "__main__":
    if sys.argv[1:] == ["--worker"]:
        worker()
    else:
        parser = argparse.ArgumentParser()
        parser.add_argument("output", type=Path)
        parser.add_argument("previous", type=Path)
        args = parser.parse_args()
        compare(args.output, args.previous)

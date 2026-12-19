"""Alternate warmed replay batches on two builds of the same axial model."""

import argparse
from contextlib import ExitStack
import hashlib
import json
import os
from pathlib import Path
import statistics
import subprocess
import sys
import time


def worker():
    import dcad._dcad
    from validate_paired_squares import cases, model

    x = list(cases(False))[-1]
    handles = [model(x, order, disk="both").capture(x, circle_segments=48) for order in (False, True)]
    y = x.copy()
    y[3] += 1e-5
    sha = lambda data: hashlib.sha256(data).hexdigest()
    hashes = [sha(h.evaluate_frozen_f64_bytes(y)) for h in handles]
    print(json.dumps(dict(sha256=sha(Path(dcad._dcad.__file__).read_bytes()),
                          outputs=hashes, x=x, edited=y)), flush=True)
    for line in sys.stdin:
        h = handles[int(line)]
        timings = []
        for _ in range(10):
            start = time.perf_counter_ns()
            h.evaluate_frozen_f64_bytes(y)
            timings.append((time.perf_counter_ns()-start)/1e6)
        print(json.dumps(timings), flush=True)


def compare(output, baseline, revision):
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  baseline_revision=revision, segments=48, builds={}, rows=[])
    with ExitStack() as stack:
        workers = {}
        for name in ("old", "current"):
            env = os.environ.copy()
            if name == "old":
                env["PYTHONPATH"] = str(baseline.resolve())
            child = stack.enter_context(subprocess.Popen(
                [sys.executable, __file__, "--worker"], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                text=True, env=env))
            workers[name] = child
            report["builds"][name] = json.loads(child.stdout.readline())
        a, b = report["builds"].values()
        if a["sha256"] == b["sha256"] or any(a[k] != b[k] for k in ("x", "edited", "outputs")):
            raise ValueError("expected distinct builds with identical inputs and replay buffers")
        for batch in range(12):
            for order in range(2):
                sequence = ["old", "current"] if (batch + order) % 2 == 0 else ["current", "old"]
                ms = {}
                for name in sequence:
                    child = workers[name]
                    print(order, file=child.stdin, flush=True)
                    ms[name] = json.loads(child.stdout.readline())
                report["rows"].append(dict(batch=batch, reverse=bool(order), ms=ms))
                output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    for order in (False, True):
        rows = [r for r in report["rows"] if r["reverse"] == order]
        paired = [[statistics.median(r["ms"][key][1:]) for r in rows] for key in workers]
        old, current = map(statistics.median, paired)
        ratios = [b/a for a, b in zip(*paired, strict=True)]
        print(order, old, current, current/old, statistics.median(ratios), min(ratios), max(ratios))


if __name__ == "__main__":
    if sys.argv[1:] == ["--worker"]:
        worker()
    else:
        parser = argparse.ArgumentParser()
        parser.add_argument("output", type=Path)
        parser.add_argument("baseline", type=Path, help="directory containing the extracted earlier wheel")
        parser.add_argument("revision", help="source commit of the earlier wheel")
        args = parser.parse_args()
        compare(args.output, args.baseline, args.revision)

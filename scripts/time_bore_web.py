"""Interleave saved baseline and current binaries for the single-fillet controls."""

import json
import os
from pathlib import Path
import subprocess
import sys


def worker():
    import hashlib
    from tempfile import TemporaryDirectory

    import solidgrad._solidgrad
    from validate_bore_web import active, inputs, part, trial

    print(hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), flush=True)
    with TemporaryDirectory() as directory:
        for line in sys.stdin:
            r = next(r for r in inputs(False) if r["id"] == int(line))
            args = r["scope"], r["x"]
            p = part(*args, r["shift"])
            trials = [trial(p, active(*args), Path(directory)/"part.step") for _ in range(6)]
            print(json.dumps(trials, allow_nan=False), flush=True)


def run(old, output):
    cpu = min(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {cpu})
    from validate_bore_web import inputs

    rows = []
    cases = [r for r in inputs(False) if r["scope"] == "one" and r["gap"] > 0]
    cmd = [sys.executable, __file__, "--worker"]
    config = dict(stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True)
    with (subprocess.Popen(cmd, env=dict(os.environ, PYTHONPATH=str(old)), **config) as baseline,
          subprocess.Popen(cmd, **config) as final):
        workers = {"old": baseline, "new": final}
        hashes = {k: p.stdout.readline().strip() for k, p in workers.items()}
        if not all(hashes.values()) or hashes["old"] == hashes["new"]:
            raise ValueError(hashes)
        # Every program starts twice with each binary. Reverse the sweep too.
        for sweep in range(4):
            for r in cases[::1 if sweep < 2 else -1]:
                order = ["old", "new"][::1 if sweep % 2 == 0 else -1]
                row = dict(**r, sweep=sweep, order=order)
                for key in order:
                    p = workers[key]
                    print(r["id"], file=p.stdin, flush=True)
                    row[key] = json.loads(p.stdout.readline())
                rows.append(row)
        for p in workers.values():
            p.stdin.close()
            if p.wait() != 0:
                raise RuntimeError("timing worker failed")
    output.write_text(json.dumps(dict(cpu=cpu, hashes=hashes, rows=rows), allow_nan=False)+"\n")


if __name__ == "__main__":
    if sys.argv[1:] == ["--worker"]:
        worker()
    else:
        import argparse
        parser = argparse.ArgumentParser()
        parser.add_argument("old", type=Path, help="directory containing the saved baseline dcad package")
        parser.add_argument("output", type=Path)
        args = parser.parse_args()
        run(args.old, args.output)

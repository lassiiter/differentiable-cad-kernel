"""Alternate isolated old and new binaries for the two variable array timings."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from time import perf_counter_ns


def sample():
    import solidgrad._solidgrad
    from probe_bore_arrays import cases, model

    rows = []
    for count, segments in ((9, 24), (12, 48)):
        case = next(c for c in cases() if len(c["order"]) == count)
        p = model(case["x"], case["order"])
        edit = case["x"].copy()
        edit[3] += 1e-5
        times = []
        for _ in range(8):
            start = perf_counter_ns()
            handle = p.capture(case["x"], circle_segments=segments, height_segments=2)
            end = perf_counter_ns()
            xyz = handle.evaluate_frozen_f64_bytes(edit)
            finish = perf_counter_ns()
            times.append(dict(capture=(end-start)/1e6, replay=(finish-end)/1e6))
        rows.append(dict(**case, segments=segments, ms=times, positions_sha256=hashlib.sha256(xyz).hexdigest()))
    return dict(sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=rows)


if __name__ == "__main__":
    if sys.argv[1:] == ["--sample"]:
        print(json.dumps(sample(), allow_nan=False))
    else:
        parser = argparse.ArgumentParser()
        parser.add_argument("output", type=Path)
        parser.add_argument("old_package", type=Path)
        args = parser.parse_args()
        runs = []
        for old in (True, False, False, True, False, True, True, False):
            env = os.environ.copy()
            if old:
                env["PYTHONPATH"] = str(args.old_package.resolve())
            value = subprocess.check_output([sys.executable, __file__, "--sample"], env=env, text=True)
            runs.append(dict(old=old, **json.loads(value)))
            args.output.write_text(json.dumps(runs, indent=2, allow_nan=False)+"\n")
            print(old, runs[-1]["sha256"], flush=True)

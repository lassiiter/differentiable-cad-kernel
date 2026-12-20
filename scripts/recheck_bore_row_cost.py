"""Alternate timing batches for matching single-bore cases with large median changes."""

import argparse
from contextlib import ExitStack
import json
import os
from pathlib import Path
import statistics
import subprocess
import sys


def worker():
    import hashlib
    from functools import partial
    import solidgrad._solidgrad
    from profile_bore_rows import hashes, model, profile

    print(hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), flush=True)
    for line in sys.stdin:
        x, segments, height = json.loads(line)
        result = profile(x, segments, partial(model, circle=True), height_segments=height)
        h = model(x, True).capture(x, circle_segments=segments, height_segments=height)
        print(json.dumps(dict(ms=result["ms"], outputs=hashes(h, x))), flush=True)


def median_ms(rows, key):
    return statistics.median(statistics.median(r["ms"][key]["warm"]) for r in rows)


def compare(directory, old, out):
    reports = {name: [json.loads((directory/f"{name}-{i}.json").read_text()) for i in (1, 2, 3)]
               for name in ("baseline", "cost")}
    results = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                   builds={}, rows=[])
    with ExitStack() as stack:
        workers = {}
        for name, data in reports.items():
            env = os.environ.copy()
            if name == "baseline":
                env["PYTHONPATH"] = str(old.resolve())
            child = stack.enter_context(subprocess.Popen([sys.executable, __file__, "--worker"],
                                        stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, env=env))
            workers[name] = child
            digest = child.stdout.readline().strip()
            if not all(digest == r["sha256"] for r in data):
                raise ValueError("build mismatch")
            results["builds"][name] = digest

        for index, base in enumerate(reports["baseline"][0]["rows"]):
            group = [[r["rows"][index] for r in data] for data in reports.values()]
            if not all(r["mesh_sha256"] == base["mesh_sha256"] for rows in group for r in rows):
                continue
            a, b = group
            keys = [k for k in base["ms"] if abs(median_ms(b, k)/median_ms(a, k)-1) > .1]
            if not keys:
                continue
            case = [base[k] for k in ("x", "segments", "height_segments")]
            entry = dict(index=index, inputs=case, outputs=base["mesh_sha256"], keys=keys, batches=[])
            results["rows"].append(entry)
            for i in range(6):
                batch = {}
                for name in list(workers)[::(-1 if i % 2 else 1)]:
                    child = workers[name]
                    print(json.dumps(case), file=child.stdin, flush=True)
                    r = json.loads(child.stdout.readline())
                    if r["outputs"] != entry["outputs"]:
                        raise ValueError("changed workload")
                    batch[name] = r["ms"]
                entry["batches"].append(batch)
                out.write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")
            for k in keys:
                old_ms, new_ms = [median_ms([dict(ms=b[name]) for b in entry["batches"]], k) for name in workers]
                print(index, k, old_ms, new_ms, new_ms/old_ms, flush=True)


if __name__ == "__main__":
    if sys.argv[1:] == ["--worker"]:
        worker()
    else:
        parser = argparse.ArgumentParser()
        parser.add_argument("directory", type=Path)
        parser.add_argument("old", type=Path)
        parser.add_argument("out", type=Path)
        args = parser.parse_args()
        compare(args.directory, args.old, args.out)

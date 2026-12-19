"""Probe the persistent joined handle, then inspect its edited STEP in OCCT."""

import argparse
from functools import partial
import json
from pathlib import Path
import tempfile

import cadquery as cq

from probe_joined_guard_pose import cases as rotations, probe as turn
from validate_joined_bores import geometry
from validate_joined_replay import archived, evaluate, SOURCES
from validate_joined_stock import cohort, mixed, reference, RES, run


def request(row, worker, timing=False, path=""):
    msg = dict(**row, path=str(path), dimensions=mixed(row)[:4], owned=True, timing=timing)
    print(json.dumps(msg), file=worker.stdin, flush=True)
    return json.loads(worker.stdout.readline())


def probe(row, worker, root):
    path = root/"accepted.step"
    result = row["result"] = request(row, worker, path=path)
    edited = mixed(row)
    expected = row["expected"] = reference(row["scope"], edited, row["shift"])["mm3"]
    if result["48"]["bytes"] != path.stat().st_size:
        return False
    step = row["step"] = geometry(cq.importers.importStep(str(path)).val(), dict(row, x=edited))
    path.unlink()
    return (step["ok"] and abs(step["volume"]/expected-1) < 1e-8
            and all(result[n]["checked"] and max(s["adjoint"] for s in result[n]["states"]) < 1e-6
                    for n in RES))


def owned(cases):
    for case in cases():
        yield dict(**case, owned=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("mode", choices=(*SOURCES, "pose", "capture"))
    args = parser.parse_args()
    m = args.mode
    if m == "capture":
        with tempfile.TemporaryDirectory() as tmp:
            ok = run(args.binary, args.output, partial(probe, root=Path(tmp)), cohort)
    elif m == "pose":
        ok = run(args.binary, args.output, turn, partial(owned, rotations))
    else:
        archive = Path("docs/results/joined-caps")
        inputs = {(r["seed"], r["id"], r["reverse"]): edits for r, edits in archived(archive, m)}
        ok = run(args.binary, args.output, partial(evaluate, inputs=inputs), partial(owned, SOURCES[m]))
    raise SystemExit(0 if ok else 1)

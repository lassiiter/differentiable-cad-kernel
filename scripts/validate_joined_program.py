"""Serialize real dcad programs and reimport the accepted edited geometry."""

import argparse
from functools import partial
import hashlib
import json
from pathlib import Path
import tempfile

import cadquery as cq

from probe_double_drilled_rounds import part
from validate_joined_bores import geometry
from validate_joined_stock import cohort, mixed, reference, RES, run


def spec(row):
    return part(row["scope"], row["x"], row["shift"]).spec_json


def request(row, worker, timing=False, path=""):
    graph = spec(row)
    msg = dict(**row, path=str(path), spec=graph, edited=mixed(row), timing=timing)
    print(json.dumps(msg), file=worker.stdin, flush=True)
    return json.loads(worker.stdout.readline())


def probe(row, worker, root):
    path = root/"accepted.step"
    result = row["result"] = request(row, worker, path=path)
    row["graph_sha256"] = hashlib.sha256(spec(row).encode()).hexdigest()
    x = mixed(row)
    expected = row["expected"] = reference(row["scope"], x, row["shift"])["mm3"]
    step = row["step"] = geometry(cq.importers.importStep(str(path)).val(), dict(row, x=x))
    path.unlink()
    return (step["ok"] and abs(step["volume"]/expected-1) < 1e-8
            and all(s["adjoint"] < 1e-6 and all(max(fd[1:]) < 1e-6 for fd in s["central"])
                    for n in RES for s in result[n]["states"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        ok = run(args.binary, args.output, partial(probe, root=Path(tmp)), cohort)
    raise SystemExit(0 if ok else 1)

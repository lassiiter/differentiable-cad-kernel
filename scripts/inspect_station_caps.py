"""Check the f32 station meshes and identify any fresh cap changes on either build."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import torch

import solidgrad._solidgrad
from validate_opening_replay import measure, valid
from validate_prism_stations import cases, build, SEED, ADDITIONAL


def inputs():
    for seed in (None, SEED, ADDITIONAL):
        for case in cases(seed is not None, seed or SEED):
            yield dict(seed=seed, **case)


def triangles(f):
    return Counter(tuple(t) for t in f.tolist())


def oriented(t):
    return min(t, t[1:]+t[:1], t[2:]+t[:2])


def inspect(row, binary):
    p, x, *_ = build(row)
    steps = (0., 1e-5, -1e-5, 5e-6, -5e-6)
    data = "".join(json.dumps(dict(spec=p.spec_json, x=[x+h]))+"\n" for h in steps)
    native = subprocess.run([binary], input=data, capture_output=True, text=True, check=True)
    details = map(json.loads, native.stdout.splitlines())
    row["checks"] = []
    for h, check in zip(steps, details, strict=True):
        v, f, n, a, _, meta = p.forward_with_normals(torch.tensor([x+h], dtype=torch.float64), retain_handle=True)
        if not h:
            base = meta.handle
            old = triangles(f)
        new = triangles(f)
        q = dict(h=h, native=check, layout=base.same_mesh_layout(meta.handle), mesh=measure(v, f, n, a))
        if not q["layout"]:
            q.update(removed=list((old-new).elements()), added=list((new-old).elements()),
                     cyclic_only=Counter(map(oriented, old.elements())) == Counter(map(oriented, new.elements())))
        row["checks"].append(q)
    return all(q["layout"] and valid(q["mesh"]) and q["native"]["ok"] for q in row["checks"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--binary", type=Path, default=Path("target/release/examples/inspect_prism"))
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  binary=hashlib.sha256(args.binary.read_bytes()).hexdigest(), rows=[])
    for row in inputs():
        try:
            row["ok"] = inspect(row, args.binary)
        except Exception as exc:
            row.update(ok=False, error=repr(exc)[:300])
        report["rows"].append(row)
        args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
        if not row["ok"]:
            print(row["id"], row.get("seed"), row.get("error", ""), flush=True)
    raise SystemExit(int(not all(r["ok"] for r in report["rows"])))

"""Separate fresh buffer equality from same-owner reuse on integrated probes."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from check_bore_study import require
from joined_fields import buffers, xyz
from validate_bore_web import steps
from validate_joined_integrated import capture, cases, header, part, stage, theta
from validate_joined_motion import maximum


def compare(out, program, q, row, x, n):
    h = steps(abs(row["gap"]))[1]
    d = np.eye(len(theta(row, x+row["shift"])))[3 if row["scope"] == "plain" else 4]
    dp, dn = map(xyz, q.directional_bytes(d.tolist()))
    out.update(h=h, signs=[])
    fields = []
    for sign in (1., -1.):
        y = x.copy()
        y[4] += sign*h
        params = theta(row, y+row["shift"])
        trial = q.trial(params, retain_for_grad=False)
        fresh = capture(program, params, n)
        p, normals, ids, owners = buffers(trial)
        v, split, faces, tags = buffers(fresh)
        require(q.same_mesh_layout(trial), "trial layout")
        record = dict(signature=fresh.signature == trial.signature,
                      same_parent=trial.same_mesh_layout(fresh),
                      slot_mm=maximum(p-v), f32=np.array_equal(p.astype("f"), v.astype("f")),
                      indices=np.array_equal(ids, faces), owners=np.array_equal(owners, tags))
        if record["indices"] and record["owners"]:
            record["normal"] = maximum(normals-split)
        fields.append((v, split))
        out["signs"].append(record)
    out["position_fd"] = maximum((fields[0][0]-fields[1][0])/(2*h)-dp)
    if all("normal" in rec for rec in out["signs"]):
        out["normal_fd"] = maximum((fields[0][1]-fields[1][1])/(2*h)-dn)
    else:
        out["missing"] = "different ordered corner buffers"


def evaluate(case, result):
    row, n = case["row"], case["segments"]
    x, shift = row["x"], row["shift"]
    program = part(row["scope"], x, shift, variable_shift=True)
    require(sha256(program.spec_json.encode()).hexdigest() == result["capture"]["graph"], "graph")
    q = capture(program, theta(row, x+shift), n)
    out = {}
    for name in ("base", "best"):
        def sample(rec):
            values = result[name]["x"]
            handle = q if name == "base" else q.trial(theta(row, values+shift))
            require(list(handle.signature.as_tuple()) == result[name]["boundary"]["signature"], "signature")
            compare(rec, program, handle, row, values, n)
        stage(out, name, sample)
    return out


def run(root, held, shard, parts, partial):
    meta = header(held)
    digest = sha256(Path(__file__).read_bytes()).hexdigest()
    for k, case in enumerate(cases(held)):
        if k % parts != shard:
            continue
        source = root/f"{k:04}.json"
        if partial and not source.exists():
            continue
        data = source.read_bytes()
        z = json.loads(data)
        require(z["case"] == case and z["header"] == meta, k)
        dest = root/f"layout-{k:04}.json"
        key = dict(source=sha256(data).hexdigest(), script=digest)
        if dest.exists():
            prev = json.loads(dest.read_bytes())
            require(all(prev[f] == v for f, v in key.items()) and "result" in prev, dest)
            continue
        try:
            result = evaluate(case, z["result"])
        except Exception as exc:
            result = dict(failure=repr(exc))
        temp = dest.with_suffix(".tmp")
        temp.write_text(json.dumps(dict(**key, result=result), allow_nan=False, separators=(",", ":")))
        temp.replace(dest)
        print(k, result.get("failure", ""), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("root", type=Path)
    ap.add_argument("--reserved", action="store_true")
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--parts", type=int, default=1)
    ap.add_argument("--partial", action="store_true", help="process completed cases during a live run")
    args = ap.parse_args()
    require(0 <= args.shard < args.parts, "shard")
    run(args.root, args.reserved, args.shard, args.parts, args.partial)

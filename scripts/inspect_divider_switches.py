"""Compare changed oriented faces and material coordinates on every failed edit."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import torch

import solidgrad._solidgrad
from validate_loft_motion import vectors
from validate_three_bores import model


def changed_faces(v, f, normals, attr, ids):
    result = {}
    for j in ids.tolist():
        face = f[j].long()
        directions = normals[attr[j].long()]

        def alignment(points):
            a, b, c = points
            cross = torch.cross(b-a, c-a, dim=0)
            return float((directions @ (cross/cross.norm())).min())

        points = v[face]
        i = int(face.argmin())
        key = tuple(torch.roll(face, -i).tolist())
        result[key] = dict(slot=j, triangle=list(key), z_mm=torch.roll(points[:, 2], -i).tolist(), min_cos=alignment(points),
                           rounded_min_cos=alignment(points.float().double()))
    return result


def inspect(case):
    p = model(case["x"], case["order"])
    t = p.initial_theta(dtype=torch.float64, requires_grad=False)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=case["segments"], mesh_dtype=u.dtype,
                                      retain_handle=True)

    v, f, m, a, _, meta = sample(t)
    handle = meta.handle
    for e in case["edits"]:
        if e["ok"]:
            continue
        u = t.clone()
        u[e["parameter"]] += e["step_mm"]
        z, g, n, b, _, trial = sample(u)
        result = dict(parameter=e["parameter"], step_mm=e["step_mm"],
                      same_layout=handle.same_mesh_layout(trial.handle),
                      same_signature=meta.signature == trial.signature)
        if result["same_layout"] != e.get("same_layout"):
            raise ValueError("layout status changed")
        if g.shape == f.shape and v.shape == z.shape:
            ids = (g != f).any(1).nonzero().flatten()
            old = changed_faces(v, f, m, a, ids)
            new = changed_faces(z, g, n, b, ids)
            result.update(changed_slots=len(ids), removed=[old[k] for k in sorted(old.keys()-new.keys())],
                          added=[new[k] for k in sorted(new.keys()-old.keys())])
        try:
            q = vectors(handle.evaluate_frozen_f64_bytes(u.tolist()))
            if q.shape == z.shape:
                result["position_mm"] = float((q-z).abs().max())
        except Exception as exc:
            result["replay_error"] = repr(exc)[:360]
        yield result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    source = json.loads(args.input.read_text())
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  source_sha256=hashlib.sha256(args.input.read_bytes()).hexdigest(), rows=[])
    if source["sha256"] != report["sha256"]:
        raise ValueError("load the same build used to produce the input")
    for case in source["rows"]:
        if case["ok"]:
            continue
        row = {k: case[k] for k in ("id", "x", "order", "segments")}
        row["changes"] = list(inspect(case))
        report["rows"].append(row)
        args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
        print(case["id"], case["segments"], len(row["changes"]), flush=True)

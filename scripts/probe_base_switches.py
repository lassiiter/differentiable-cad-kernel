"""Recheck the exact failed signed endpoints on any release build, including f32 winding."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np

import solidgrad._solidgrad
from probe_bore_arrays import model


def faces(plan):
    return np.frombuffer(plan.triangles_u32_bytes(), np.uint32).reshape(-1, 3)


def quality(plan):
    xyz = np.frombuffer(plan.vertices_f64_bytes(), np.float64).reshape(-1, 3)
    indices = faces(plan)

    def cross(v):
        a, b, c = v[indices].transpose(1, 0, 2)
        return np.cross(b-a, c-a)

    exact = cross(xyz)
    rounded = cross(xyz.astype(np.float32).astype(float))
    alignment = np.einsum("ij,ij->i", exact, rounded)/np.linalg.norm(exact, axis=1)
    return dict(rounded_min_projected_mm2=float(alignment.min()/2),
                nonpositive=int((alignment <= 0).sum()), worst_slot=int(np.argmin(alignment)))


def probe(row):
    x = row["x"]
    p = model(x, row["order"])
    base = p.capture(x, circle_segments=row["segments"])
    result = dict(id=row["id"], segments=row["segments"], base=quality(base), edits=[])
    f = faces(base)
    for q in row["probes"]:
        for e in q["ends"]:
            if e["ok"]:
                continue
            delta = e["sign"]*q["h"]
            u = x.copy()
            u[q["parameter"]] += delta
            edited = p.capture(u, circle_segments=row["segments"], expected_signature=base.signature)
            g = faces(edited)
            slots = np.flatnonzero((g != f).any(axis=1))
            check = dict(parameter=q["parameter"], delta=delta,
                         same_layout=base.same_mesh_layout(edited), **quality(edited),
                         slots=slots.tolist(), original=f[slots].tolist(), edited=g[slots].tolist())
            result["edits"].append(check)
    result["ok"] = (not result["base"]["nonpositive"]
                    and all(e["same_layout"] and not e["nonpositive"] for e in result["edits"]))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    raw = args.source.read_bytes()
    result = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  source_sha256=hashlib.sha256(raw).hexdigest(), rows=[])
    for row in json.loads(raw)["rows"]:
        if not row["ok"]:
            q = probe(row)
            result["rows"].append(q)
            args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
            print(q["id"], q["segments"], q["ok"], sum(e["nonpositive"] for e in q["edits"]), flush=True)
    raise SystemExit(int(not all(q["ok"] for q in result["rows"])))

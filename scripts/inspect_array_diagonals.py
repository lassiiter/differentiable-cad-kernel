"""Locate every connectivity change, measuring both diagonals at the edited point."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import solidgrad._solidgrad
import numpy as np
from probe_bore_arrays import model


def altitudes(points, triangles):
    a, b, c = points[triangles].transpose(1, 0, 2)
    lengths = [np.linalg.norm(u-v, axis=1) for u, v in ((a, b), (b, c), (a, c))]
    return (np.linalg.norm(np.cross(b-a, c-a), axis=1)/np.maximum.reduce(lengths)).tolist()


def diagnose(row):
    x = row["x"]
    p = model(x, row["order"])
    n = row["segments"]
    base = p.capture(x, circle_segments=n)
    tris = np.frombuffer(base.triangles_u32_bytes(), np.uint32).reshape(-1, 3)
    result = []
    for q in row["probes"]:
        for e in q["ends"]:
            if e["same_layout"]:
                continue
            delta = q["h"]*e["sign"]
            u = x.copy()
            u[q["parameter"]] += delta
            trial = p.capture(u, circle_segments=n, expected_signature=base.signature)
            if base.same_mesh_layout(trial):
                raise ValueError("expected layout change")
            fresh = np.frombuffer(trial.triangles_u32_bytes(), np.uint32).reshape(-1, 3)
            v, z = [np.frombuffer(h.vertices_f64_bytes(), np.float64).reshape(-1, 3) for h in (base, trial)]
            slots = np.flatnonzero((fresh != tris).any(axis=1))
            old, new = tris[slots], fresh[slots]
            ids = np.unique(old)
            result.append(dict(parameter=q["parameter"], delta=delta, slots=slots.tolist(),
                               before=old.tolist(), after=new.tolist(), ids=ids.tolist(),
                               nominal_mm=v[ids].tolist(), edited_mm=z[ids].tolist(),
                               original_mm=altitudes(v, old), retained_mm=altitudes(z, old),
                               fresh_mm=altitudes(z, new)))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    raw = args.source.read_bytes()
    data = json.loads(raw)
    sha = hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest()
    if data["sha256"] != sha:
        raise ValueError("use the extension from the motion study")
    result = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=sha, source_sha256=hashlib.sha256(raw).hexdigest(), rows=[])
    for r in data["rows"]:
        if not r["ok"]:
            result["rows"].append(dict(group=r["group"], id=r["id"], segments=r["segments"], changes=diagnose(r)))
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")

"""Check normal agreement on ordinary f32 meshes from validate_rotated_mesh."""

import argparse
import json
from pathlib import Path
import subprocess

import numpy as np

from validate_bicubic_block import roof
from validate_rotated_mesh import call, sha, unpack


def probe(case, data):
    p, f, top, _ = unpack(data)
    x, z = np.radians([case["rx"], case["rz"]])
    sx, sz = np.sin([x, z])
    cx, cz = np.cos([x, z])
    # The native single Rotate node applies Z before X.
    rot = np.array([[cz, -sz, 0.], [cx*sz, cx*cz, -sx], [sx*sz, sx*cz, cx]])
    np.testing.assert_allclose(rot[:, 2], data["axis"], atol=1e-12)
    w, d = case["width"], case["depth"]
    tri = p[f[top]]
    u, v, height = (tri @ rot).transpose(2, 0, 1)
    h, dx, dy = roof([w, d, case["height"], *case["lifts"]], u/w, v/d)
    normals = np.stack([-dx, -dy, np.ones_like(dx)], axis=-1) @ rot.T
    normals /= np.linalg.norm(normals, axis=-1, keepdims=True)
    row = dict(triangles=len(tri), max_height_error_mm=float(np.abs(h-height).max()))
    for dtype in (np.float64, np.float32):
        a, b, c = tri.astype(dtype).transpose(1, 0, 2)
        cross = np.cross(b-a, c-a)
        projected = cross @ rot[:, 2].astype(dtype)
        cosine = (cross[:, None, :]*normals.astype(dtype)).sum(-1)
        cosine /= np.linalg.norm(cross, axis=-1).clip(min=1e-30)[:, None]
        row[dtype.__name__] = dict(nonpositive=int((projected <= 0).sum()),
                                  disagree=int((cosine.min(axis=1) <= 0).sum()), min_cos=float(cosine.min()))
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("sources", type=Path, nargs="+")
    parser.add_argument("--binary", type=Path, default=Path("target/release/examples/inspect_opening_mesh"))
    args = parser.parse_args()
    rows = []
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=sha(args.binary), rows=rows)
    for source in args.sources:
        for i, sample in enumerate(json.loads(source.read_text())["rows"]):
            case = sample["case"]
            row = dict(source=source.name, index=i)
            try:
                row.update(probe(case, call(args.binary, case)))
            except Exception as exc:
                row["error"] = repr(exc)[:500]
            rows.append(row)
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(len(rows), "rows,", sum("error" in r for r in rows), "errors")

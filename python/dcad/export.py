"""Fast vectorized binary STL mesh exporter.

For simulator-ready OpenUSD + UsdPhysics, MJCF (MuJoCo), URDF, and STEP export
with exact divergence-theorem mass/inertia and kinematic joints, use `dcad.sim`
(`Assembly`, `export_part`).
"""

from __future__ import annotations

import struct
from pathlib import Path
from typing import Any

import numpy as np


_STL_DTYPE = np.dtype(
    [
        ("normal", "<f4", (3,)),
        ("v0", "<f4", (3,)),
        ("v1", "<f4", (3,)),
        ("v2", "<f4", (3,)),
        ("attr", "<u2"),
    ]
)


def _to_numpy_mesh(verts: Any, faces: Any) -> tuple[np.ndarray, np.ndarray]:
    if hasattr(verts, "detach"):
        v = verts.detach().cpu().numpy()
    else:
        v = np.asarray(verts)
    if hasattr(faces, "detach"):
        f = faces.detach().cpu().numpy()
    else:
        f = np.asarray(faces)
    return np.ascontiguousarray(v, dtype=np.float32), np.ascontiguousarray(f, dtype=np.int64)


def export_stl(verts: Any, faces: Any, path: str | Path) -> Path:
    """Write a binary STL file from `(verts, faces)` using vectorized NumPy packing."""
    v, f = _to_numpy_mesh(verts, faces)
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)

    p0 = v[f[:, 0]]
    p1 = v[f[:, 1]]
    p2 = v[f[:, 2]]
    normals = np.cross(p1 - p0, p2 - p0)
    norms = np.linalg.norm(normals, axis=-1, keepdims=True)
    normals = np.where(norms > 1e-12, normals / np.maximum(norms, 1e-12), 0.0)

    records = np.zeros(len(f), dtype=_STL_DTYPE)
    records["normal"] = normals
    records["v0"] = p0
    records["v1"] = p1
    records["v2"] = p2
    records["attr"] = 0

    header = b"dcad binary STL".ljust(80, b"\x00")
    with out.open("wb") as fh:
        fh.write(header)
        fh.write(struct.pack("<I", len(f)))
        fh.write(records.tobytes())
    return out

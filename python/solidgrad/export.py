"""Fast vectorized binary STL mesh exporter.

For simulator-ready OpenUSD + UsdPhysics, MJCF (MuJoCo), URDF, and STEP export
with exact divergence-theorem mass/inertia and kinematic joints, use `solidgrad.sim`
(`Assembly`, `export_part`).
"""

from __future__ import annotations

import struct
from pathlib import Path
from typing import Any

import numpy as np

from ._solidgrad import CadBuildError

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
    dtype = np.float32 if v.dtype == np.float32 else np.float64
    return np.ascontiguousarray(v, dtype=dtype), np.ascontiguousarray(f, dtype=np.int64)


def export_stl(verts: Any, faces: Any, path: str | Path) -> Path:
    """Write binary STL, rejecting float32 triangle collapse or inversion before opening the file."""
    source, f = _to_numpy_mesh(verts, faces)
    with np.errstate(over="ignore"):
        v = source.astype(np.float32, copy=False)
    if not np.isfinite(v).all():
        raise CadBuildError("float32 STL contains non-finite coordinates")
    p0, p1, p2 = (v[f[:, j]] for j in range(3))
    # STL stores rounded positions. Widen those coordinates for the
    # cross product so small but valid triangles get a unit normal.
    a, b, c = (p.astype(np.float64) for p in (p0, p1, p2))
    normals = np.cross(b-a, c-a)
    lengths = np.linalg.norm(normals, axis=-1, keepdims=True)
    if source.dtype == np.float32:
        # No rounding here. A caller that already cast the vertices has
        # lost the original orientation, but we can still detect collapse.
        bad = np.flatnonzero(lengths == 0.)
    else:
        p = source[f[:, 0]]
        orig = np.cross(source[f[:, 1]] - p, source[f[:, 2]] - p)
        bad = np.flatnonzero(np.einsum("ij,ij->i", normals, orig) <= 0.)
    if bad.size:
        raise CadBuildError(
            f"float32 STL has a flat or inverted triangle {bad[0]}. Use STEP or a local coordinate frame."
        )
    normals /= lengths
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)

    records = np.zeros(len(f), dtype=_STL_DTYPE)
    records["normal"] = normals
    records["v0"] = p0
    records["v1"] = p1
    records["v2"] = p2
    records["attr"] = 0

    header = b"solidgrad binary STL".ljust(80, b"\x00")
    with out.open("wb") as fh:
        fh.write(header)
        fh.write(struct.pack("<I", len(f)))
        fh.write(records.tobytes())
    return out

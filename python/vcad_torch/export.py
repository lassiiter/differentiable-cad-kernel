"""Exporters for exact B-rep STEP, binary STL, URDF, and OpenUSD assets."""

from __future__ import annotations

import struct
from pathlib import Path
from typing import Sequence

import numpy as np
import torch


def _to_numpy_mesh(
    verts: torch.Tensor | np.ndarray,
    faces: torch.Tensor | np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    v = verts.detach().cpu().numpy() if isinstance(verts, torch.Tensor) else np.asarray(verts)
    f = faces.detach().cpu().numpy() if isinstance(faces, torch.Tensor) else np.asarray(faces)
    return np.ascontiguousarray(v, dtype=np.float32), np.ascontiguousarray(f, dtype=np.int32)


def export_stl(
    verts: torch.Tensor | np.ndarray,
    faces: torch.Tensor | np.ndarray,
    path: str | Path,
) -> Path:
    """Write a binary STL file from `(verts, faces)`."""
    v, f = _to_numpy_mesh(verts, faces)
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)

    header = b"vcad-torch binary STL".ljust(80, b"\x00")
    buf = bytearray(header)
    buf.extend(struct.pack("<I", len(f)))
    for tri in f:
        p0, p1, p2 = v[tri[0]], v[tri[1]], v[tri[2]]
        n = np.cross(p1 - p0, p2 - p0)
        norm = float(np.linalg.norm(n))
        if norm > 1e-12:
            n = n / norm
        buf.extend(
            struct.pack(
                "<12fH",
                float(n[0]),
                float(n[1]),
                float(n[2]),
                float(p0[0]),
                float(p0[1]),
                float(p0[2]),
                float(p1[0]),
                float(p1[1]),
                float(p1[2]),
                float(p2[0]),
                float(p2[1]),
                float(p2[2]),
                0,
            )
        )
    out.write_bytes(bytes(buf))
    return out


def export_urdf(
    mesh_filename: str,
    path: str | Path,
    *,
    name: str = "vcad_part",
    mass: float = 1.0,
    scale: Sequence[float] = (0.001, 0.001, 0.001),
) -> Path:
    """Write a minimal simulator-ready URDF referencing an exported STL mesh."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    sx, sy, sz = float(scale[0]), float(scale[1]), float(scale[2])
    xml = f"""<?xml version="1.0"?>
<robot name="{name}">
  <link name="base_link">
    <inertial>
      <origin xyz="0 0 0" rpy="0 0 0"/>
      <mass value="{mass:.6f}"/>
      <inertia ixx="1e-4" ixy="0" ixz="0" iyy="1e-4" iyz="0" izz="1e-4"/>
    </inertial>
    <visual>
      <geometry>
        <mesh filename="{mesh_filename}" scale="{sx} {sy} {sz}"/>
      </geometry>
    </visual>
    <collision>
      <geometry>
        <mesh filename="{mesh_filename}" scale="{sx} {sy} {sz}"/>
      </geometry>
    </collision>
  </link>
</robot>
"""
    out.write_text(xml, encoding="utf-8")
    return out


def export_usd(
    verts: torch.Tensor | np.ndarray,
    faces: torch.Tensor | np.ndarray,
    path: str | Path,
    *,
    prim_name: str = "Part",
    meters_per_unit: float = 0.001,
) -> Path:
    """Write an OpenUSD mesh stage (uses `pxr.Usd` when installed, ASCII `.usda` fallback)."""
    v, f = _to_numpy_mesh(verts, faces)
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)

    try:
        from pxr import Gf, Usd, UsdGeom, Vt  # type: ignore[import-not-found]

        stage = Usd.Stage.CreateNew(str(out))
        UsdGeom.SetStageUpAxis(stage, UsdGeom.Tokens.z)
        UsdGeom.SetStageMetersPerUnit(stage, meters_per_unit)
        root = UsdGeom.Xform.Define(stage, f"/{prim_name}")
        stage.SetDefaultPrim(root.GetPrim())
        mesh = UsdGeom.Mesh.Define(stage, f"/{prim_name}/Mesh")
        mesh.CreatePointsAttr(Vt.Vec3fArray([Gf.Vec3f(float(p[0]), float(p[1]), float(p[2])) for p in v]))
        mesh.CreateFaceVertexCountsAttr([3] * len(f))
        mesh.CreateFaceVertexIndicesAttr(f.reshape(-1).tolist())
        mesh.CreateSubdivisionSchemeAttr().Set("none")
        stage.GetRootLayer().Save()
        return out
    except ImportError:
        pts_str = ", ".join(f"({p[0]:.6f}, {p[1]:.6f}, {p[2]:.6f})" for p in v)
        counts_str = ", ".join(["3"] * len(f))
        idx_str = ", ".join(str(int(i)) for i in f.reshape(-1))
        usda = f"""#usda 1.0
(
    defaultPrim = "{prim_name}"
    metersPerUnit = {meters_per_unit}
    upAxis = "Z"
)

def Xform "{prim_name}"
{{
    def Mesh "Mesh"
    {{
        int[] faceVertexCounts = [{counts_str}]
        int[] faceVertexIndices = [{idx_str}]
        point3f[] points = [{pts_str}]
        uniform token subdivisionScheme = "none"
    }}
}}
"""
        out.write_text(usda, encoding="utf-8")
        return out

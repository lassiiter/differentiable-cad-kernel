"""Simulator-native asset export & differentiable multi-link assemblies.

Exports exact B-rep CAD assemblies to OpenUSD + UsdPhysics (Isaac Sim), MJCF
(MuJoCo), URDF, and STEP, and provides a unified differentiable `Assembly.forward`
sharing the exact same kinematic tree for PyTorch / `nvdiffrast` optimization.
"""

from __future__ import annotations

import math
import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Literal, Optional, Sequence, Union

import numpy as np
import torch

from .cad import CompiledProgram
from .export import export_stl
from .transforms import rodrigues_matrix, rpy_to_matrix_torch

JointType = Literal["fixed", "revolute", "continuous", "prismatic"]

_VALID_IDENT = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")


def _validate_ident(name: str, kind: str) -> str:
    if not isinstance(name, str) or not _VALID_IDENT.match(name):
        raise ValueError(
            f"{kind} name {name!r} must be a valid USD/XML identifier matching [A-Za-z_][A-Za-z0-9_]*"
        )
    return name


def _unit_axis_np(axis: Sequence[float]) -> np.ndarray:
    a = np.asarray(axis, dtype=np.float64)
    if a.shape != (3,) or not np.all(np.isfinite(a)):
        raise ValueError(f"Joint axis must be a finite 3-vector, got {axis!r}")
    n = float(np.linalg.norm(a))
    if n < 1e-12:
        raise ValueError(f"Joint axis must be non-zero, got {axis!r}")
    return a / n


# ---------------------------------------------------------------------------
# Mass properties (centroid-shifted for cancellation-free inertia)
# ---------------------------------------------------------------------------


def mass_properties(
    verts: torch.Tensor,
    faces: torch.Tensor,
    density: float = 1.0,
) -> dict[str, torch.Tensor]:
    """Differentiable mass properties of a closed, outward-wound triangle mesh.

    Shifts vertices by their mean before integrating second moments to avoid
    parallel-axis catastrophic cancellation on off-origin parts (especially in
    float32).
    """
    if not math.isfinite(density) or density <= 0.0:
        raise ValueError(f"density must be positive and finite, got {density}")
    f = faces.long()
    v0 = verts.mean(dim=0).detach()
    v = verts - v0

    a, b, c = v[f[:, 0]], v[f[:, 1]], v[f[:, 2]]
    det = (a * torch.cross(b, c, dim=-1)).sum(dim=-1)
    volume = det.sum() / 6.0
    s = a + b + c
    first_rel = (det[:, None] * s).sum(dim=0) / 24.0

    def outer(x: torch.Tensor) -> torch.Tensor:
        return x[:, :, None] * x[:, None, :]

    second_rel = (det[:, None, None] * (outer(a) + outer(b) + outer(c) + outer(s))).sum(dim=0) / 120.0
    second_rel = density * second_rel
    mass = density * volume
    com_rel = first_rel / volume
    com = v0 + com_rel

    eye = torch.eye(3, dtype=verts.dtype, device=verts.device)
    inertia_v0 = torch.trace(second_rel) * eye - second_rel
    inertia = inertia_v0 - mass * (torch.dot(com_rel, com_rel) * eye - torch.outer(com_rel, com_rel))
    inertia_origin = inertia + mass * (torch.dot(com, com) * eye - torch.outer(com, com))
    return {
        "volume": volume,
        "mass": mass,
        "com": com,
        "inertia_origin": inertia_origin,
        "inertia": inertia,
    }


@dataclass(frozen=True)
class InertialSI:
    """Rigid-body inertial in SI units, expressed in the link frame."""

    mass: float
    com: np.ndarray  # (3,) metres
    inertia: np.ndarray  # (3, 3) kg m^2 about the centre of mass
    volume_m3: float

    def principal(self) -> tuple[np.ndarray, np.ndarray]:
        """Principal moments ``(3,)`` and a right-handed rotation whose columns are the axes."""
        sym = 0.5 * (self.inertia + self.inertia.T)
        evals, evecs = np.linalg.eigh(sym)
        if not np.all(np.isfinite(evals)) or float(np.min(evals)) <= 0.0:
            raise ValueError(f"Non-positive principal inertia eigenvalues: {evals.tolist()}")
        if np.linalg.det(evecs) < 0.0:
            evecs[:, 0] = -evecs[:, 0]
        return evals, evecs


# ---------------------------------------------------------------------------
# Rotation & mesh helpers (quaternions are (w, x, y, z))
# ---------------------------------------------------------------------------


def rpy_to_matrix(rpy: Sequence[float]) -> np.ndarray:
    """URDF fixed-axis roll/pitch/yaw: ``R = Rz(yaw) @ Ry(pitch) @ Rx(roll)``."""
    r, p, y = (float(v) for v in rpy)
    cr, sr, cp, sp, cy, sy = math.cos(r), math.sin(r), math.cos(p), math.sin(p), math.cos(y), math.sin(y)
    rx = np.array([[1, 0, 0], [0, cr, -sr], [0, sr, cr]])
    ry = np.array([[cp, 0, sp], [0, 1, 0], [-sp, 0, cp]])
    rz = np.array([[cy, -sy, 0], [sy, cy, 0], [0, 0, 1]])
    return rz @ ry @ rx


def matrix_to_quat(m: np.ndarray) -> np.ndarray:
    """Rotation matrix to unit quaternion ``(w, x, y, z)`` with ``w >= 0``."""
    m = np.asarray(m, dtype=np.float64)
    tr = m[0, 0] + m[1, 1] + m[2, 2]
    if tr > 0.0:
        s = math.sqrt(tr + 1.0) * 2.0
        q = np.array([0.25 * s, (m[2, 1] - m[1, 2]) / s, (m[0, 2] - m[2, 0]) / s, (m[1, 0] - m[0, 1]) / s])
    elif m[0, 0] > m[1, 1] and m[0, 0] > m[2, 2]:
        s = math.sqrt(1.0 + m[0, 0] - m[1, 1] - m[2, 2]) * 2.0
        q = np.array([(m[2, 1] - m[1, 2]) / s, 0.25 * s, (m[0, 1] + m[1, 0]) / s, (m[0, 2] + m[2, 0]) / s])
    elif m[1, 1] > m[2, 2]:
        s = math.sqrt(1.0 + m[1, 1] - m[0, 0] - m[2, 2]) * 2.0
        q = np.array([(m[0, 2] - m[2, 0]) / s, (m[0, 1] + m[1, 0]) / s, 0.25 * s, (m[1, 2] + m[2, 1]) / s])
    else:
        s = math.sqrt(1.0 + m[2, 2] - m[0, 0] - m[1, 1]) * 2.0
        q = np.array([(m[1, 0] - m[0, 1]) / s, (m[0, 2] + m[2, 0]) / s, (m[1, 2] + m[2, 1]) / s, 0.25 * s])
    q = q / np.linalg.norm(q)
    return -q if q[0] < 0.0 else q


def quat_to_matrix(q: Sequence[float]) -> np.ndarray:
    w, x, y, z = (float(v) for v in q)
    return np.array(
        [
            [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
            [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
            [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
        ]
    )


def quat_mul(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    aw, ax, ay, az = a
    bw, bx, by, bz = b
    return np.array(
        [
            aw * bw - ax * bx - ay * by - az * bz,
            aw * bx + ax * bw + ay * bz - az * by,
            aw * by - ax * bz + ay * bw + az * bx,
            aw * bz + ax * by - ay * bx + az * bw,
        ]
    )


def quat_x_to(axis: Sequence[float]) -> np.ndarray:
    """Shortest-arc quaternion rotating +X onto ``axis``."""
    a = _unit_axis_np(axis)
    d = float(a[0])
    if d < -1.0 + 1e-12:
        return np.array([0.0, 0.0, 0.0, 1.0])
    q = np.array([1.0 + d, 0.0, -a[2], a[1]])
    return q / np.linalg.norm(q)


def _fmt(v: Union[float, Sequence[float]]) -> str:
    if isinstance(v, (int, float, np.floating)):
        return f"{float(v):.9g}"
    return " ".join(f"{float(x):.9g}" for x in v)


def _creased_facevarying_normals(verts: np.ndarray, faces: np.ndarray, crease_deg: float = 30.0) -> np.ndarray:
    """Compute crease-aware face-varying normals `(M * 3, 3)` for crisp CAD shading in OpenUSD."""
    f = np.asarray(faces, dtype=np.int64)
    p0, p1, p2 = verts[f[:, 0]], verts[f[:, 1]], verts[f[:, 2]]
    fn = np.cross(p1 - p0, p2 - p0)
    lens = np.linalg.norm(fn, axis=-1, keepdims=True)
    fn = np.where(lens > 1e-15, fn / np.maximum(lens, 1e-15), np.array([0.0, 0.0, 1.0]))

    cos_thr = math.cos(math.radians(crease_deg))
    # Map each vertex to incident face indices.
    inc: list[list[int]] = [[] for _ in range(len(verts))]
    for fi, tri in enumerate(f):
        inc[tri[0]].append(fi)
        inc[tri[1]].append(fi)
        inc[tri[2]].append(fi)

    out = np.empty((len(f) * 3, 3), dtype=np.float32)
    for fi, tri in enumerate(f):
        n0 = fn[fi]
        for corner in range(3):
            vi = tri[corner]
            acc = np.zeros(3, dtype=np.float64)
            for nb in inc[vi]:
                if float(np.dot(n0, fn[nb])) >= cos_thr:
                    acc += fn[nb]
            norm = float(np.linalg.norm(acc))
            out[fi * 3 + corner] = (acc / norm if norm > 1e-12 else n0).astype(np.float32)
    return out


def _decompose_convex_hulls(
    verts_m: np.ndarray,
    faces: np.ndarray,
    *,
    threshold: float = 0.05,
) -> list[tuple[np.ndarray, np.ndarray]]:
    """Decompose a concave triangle mesh into convex hull parts via `coacd`."""
    try:
        import coacd  # type: ignore[import-not-found]
    except ImportError as exc:
        raise ImportError(
            "convex_decomposition=True requires the `coacd` package (`pip install coacd`)."
        ) from exc

    mesh = coacd.Mesh(np.asarray(verts_m, dtype=np.float64), np.asarray(faces, dtype=np.int32))
    parts = coacd.run_coacd(mesh, threshold=threshold)
    return [(np.asarray(vs, dtype=np.float64), np.asarray(fs, dtype=np.int64)) for vs, fs in parts]


# ---------------------------------------------------------------------------
# Assembly model (unified differentiable forward + sim export)
# ---------------------------------------------------------------------------


@dataclass
class Joint:
    """Joint connecting a link to its parent (URDF semantics)."""

    type: JointType = "fixed"
    axis: tuple[float, float, float] = (0.0, 0.0, 1.0)
    lower: Optional[float] = None  # radians (revolute) or model units (prismatic)
    upper: Optional[float] = None
    effort: float = 10.0
    velocity: float = 5.0
    damping: float = 0.0

    def __post_init__(self) -> None:
        if self.type not in ("fixed", "revolute", "continuous", "prismatic"):
            raise ValueError(f"Unsupported joint type {self.type!r}")
        if self.type != "fixed":
            _unit_axis_np(self.axis)
        if (self.lower is None) != (self.upper is None):
            raise ValueError(
                f"Joint limits must either both be set or both be None, got ({self.lower}, {self.upper})"
            )
        if self.lower is not None and self.upper is not None and self.lower > self.upper:
            raise ValueError(f"Joint lower limit {self.lower} exceeds upper limit {self.upper}")
        if self.damping < 0.0 or not math.isfinite(self.damping):
            raise ValueError(f"Joint damping must be finite and >= 0, got {self.damping}")


@dataclass
class Link:
    name: str
    verts: np.ndarray  # (N, 3) model units, link frame
    faces: np.ndarray  # (M, 3) int
    density: float  # kg / m^3
    parent: Optional[str] = None
    origin_xyz: np.ndarray = field(default_factory=lambda: np.zeros(3))  # model units, in parent frame
    origin_rpy: np.ndarray = field(default_factory=lambda: np.zeros(3))  # radians
    origin_xyz_fn: Optional[Callable[[torch.Tensor], torch.Tensor]] = None
    joint: Joint = field(default_factory=Joint)
    color: tuple[float, float, float, float] = (0.7, 0.7, 0.75, 1.0)
    program: Optional[CompiledProgram] = None
    theta: Optional[list[float]] = None


class Assembly:
    """A kinematic tree of B-rep parts with joints, supporting both differentiable
    PyTorch/`nvdiffrast` forward passes AND OpenUSD / MJCF / URDF / STEP export.
    """

    def __init__(self, name: str, *, unit_scale: float = 1e-3, fixed_base: bool = True) -> None:
        self.name = _validate_ident(name, "Assembly")
        if not math.isfinite(unit_scale) or unit_scale <= 0.0:
            raise ValueError(f"unit_scale must be positive and finite, got {unit_scale}")
        self.unit_scale = float(unit_scale)
        self.fixed_base = bool(fixed_base)
        self._links: dict[str, Link] = {}

    # -- construction -------------------------------------------------------

    def add_link(
        self,
        name: str,
        part: Union[CompiledProgram, tuple[Any, Any]],
        *,
        theta: Optional[Union[torch.Tensor, Sequence[float]]] = None,
        density: float = 1000.0,
        parent: Optional[str] = None,
        origin_xyz: Union[Sequence[float], Callable[[torch.Tensor], torch.Tensor]] = (0.0, 0.0, 0.0),
        origin_rpy: Sequence[float] = (0.0, 0.0, 0.0),
        joint: Optional[Joint] = None,
        color: tuple[float, float, float, float] = (0.7, 0.7, 0.75, 1.0),
        circle_segments: int = 32,
        height_segments: int = 2,
    ) -> Link:
        """Add a link from a compiled CAD program or a `(verts, faces)` pair.

        `origin_xyz` may be a static 3-vector in model units OR a callable
        `fn(theta) -> Tensor(3,)` when the joint attachment moves with CAD
        parameters (used by both `Assembly.forward` and rest-pose export).
        """
        _validate_ident(name, "Link")
        if name in self._links:
            raise ValueError(f"Duplicate link name {name!r}")
        if parent is not None and parent not in self._links:
            raise ValueError(f"Parent link {parent!r} must be added before {name!r}")
        if parent is None and any(l.parent is None for l in self._links.values()):
            raise ValueError("Assembly already has a root link; give this link a parent")

        program: Optional[CompiledProgram] = None
        theta_list: Optional[list[float]] = None
        th_t: Optional[torch.Tensor] = None
        if isinstance(part, CompiledProgram):
            program = part
            th = part.initial_theta(dtype=torch.float64, requires_grad=False) if theta is None else theta
            th_t = th.detach().to("cpu", torch.float64) if isinstance(th, torch.Tensor) else torch.tensor(list(th), dtype=torch.float64)
            theta_list = th_t.tolist()
            with torch.no_grad():
                v, f, _ = part(th_t, circle_segments=circle_segments, height_segments=height_segments)
            verts = v.detach().cpu().numpy().astype(np.float64)
            faces = f.detach().cpu().numpy().astype(np.int64)
        else:
            v, f = part
            verts = (v.detach().cpu().numpy() if isinstance(v, torch.Tensor) else np.asarray(v)).astype(np.float64)
            faces = (f.detach().cpu().numpy() if isinstance(f, torch.Tensor) else np.asarray(f)).astype(np.int64)

        origin_fn: Optional[Callable[[torch.Tensor], torch.Tensor]] = None
        if callable(origin_xyz):
            origin_fn = origin_xyz
            if th_t is not None:
                with torch.no_grad():
                    ox_np = origin_fn(th_t).detach().cpu().numpy().astype(np.float64)
            else:
                ox_np = np.zeros(3, dtype=np.float64)
        else:
            ox_np = np.asarray(origin_xyz, dtype=np.float64)
            if ox_np.shape != (3,) or not np.all(np.isfinite(ox_np)):
                raise ValueError(f"origin_xyz must be a finite 3-vector, got {origin_xyz!r}")

        rpy_np = np.asarray(origin_rpy, dtype=np.float64)
        if rpy_np.shape != (3,) or not np.all(np.isfinite(rpy_np)):
            raise ValueError(f"origin_rpy must be a finite 3-vector, got {origin_rpy!r}")

        if joint is None:
            joint = Joint("fixed")
        if parent is None and joint.type != "fixed":
            raise ValueError("The root link cannot have a moving joint; use fixed_base=False for a floating root")

        link = Link(
            name=name,
            verts=verts,
            faces=faces,
            density=float(density),
            parent=parent,
            origin_xyz=ox_np,
            origin_rpy=rpy_np,
            origin_xyz_fn=origin_fn,
            joint=joint,
            color=tuple(float(c) for c in color),  # type: ignore[arg-type]
            program=program,
            theta=theta_list,
        )
        self._links[name] = link
        return link

    # -- differentiable forward pass ----------------------------------------

    def forward(
        self,
        theta: Union[torch.Tensor, dict[str, torch.Tensor]],
        q: Optional[dict[str, Union[torch.Tensor, float]]] = None,
        *,
        circle_segments: int = 24,
        height_segments: int = 2,
        probe_h: float = 1e-6,
        mesh_dtype: Optional[torch.dtype] = None,
    ) -> tuple[torch.Tensor, torch.Tensor, dict[str, Any]]:
        """Differentiable multi-link kinematic forward pass in model units.

        Uses the exact same tree, `origin_xyz`, `origin_rpy`, and `Joint`
        definitions as USD / MJCF / URDF export so optimization and simulation
        can never drift out of sync.

        Args:
            theta: Either a single shared `Tensor` (when links share a `Model`
                via `Model.compile_many`) or `{link_name: theta_tensor}`.
            q: Optional `{link_name: angle_rad_or_disp}` joint coordinates
                (tensors carry gradients cleanly through `rodrigues_matrix`).
        """
        q_map = q or {}
        ref_t = theta if isinstance(theta, torch.Tensor) else next(iter(theta.values()))
        device = ref_t.device
        out_dtype = mesh_dtype if mesh_dtype is not None else ref_t.dtype

        poses: dict[str, tuple[torch.Tensor, torch.Tensor]] = {}
        all_verts: list[torch.Tensor] = []
        all_faces: list[torch.Tensor] = []
        metas: dict[str, Any] = {}
        vert_offset = 0

        for link in self._ordered():
            link_theta = theta if isinstance(theta, torch.Tensor) else theta.get(link.name)
            if link.program is not None:
                if link_theta is None:
                    raise KeyError(f"Missing theta tensor for program-backed link {link.name!r}")
                lv, lf, lmeta = link.program(
                    link_theta,
                    circle_segments=circle_segments,
                    height_segments=height_segments,
                    probe_h=probe_h,
                    mesh_dtype=out_dtype,
                )
                metas[link.name] = lmeta
            else:
                lv = torch.tensor(link.verts, device=device, dtype=out_dtype)
                lf = torch.tensor(link.faces, device=device, dtype=torch.int32)

            if link.origin_xyz_fn is not None and link_theta is not None:
                o_xyz = link.origin_xyz_fn(link_theta).to(device=device, dtype=out_dtype)
            else:
                o_xyz = torch.tensor(link.origin_xyz, device=device, dtype=out_dtype)
            o_rpy = torch.tensor(link.origin_rpy, device=device, dtype=out_dtype)
            r_origin = rpy_to_matrix_torch(o_rpy)

            # Joint transform in child frame at origin (0, 0, 0).
            j = link.joint
            q_val = q_map.get(link.name, q_map.get(f"{link.name}_joint", 0.0))
            if isinstance(q_val, torch.Tensor):
                q_t = q_val.to(device=device, dtype=out_dtype)
            else:
                q_t = torch.tensor(float(q_val), device=device, dtype=out_dtype)

            r_joint = torch.eye(3, device=device, dtype=out_dtype)
            t_joint = torch.zeros(3, device=device, dtype=out_dtype)
            if link.parent is not None and j.type != "fixed":
                axis_t = torch.tensor(_unit_axis_np(j.axis), device=device, dtype=out_dtype)
                if j.type in ("revolute", "continuous"):
                    r_joint = rodrigues_matrix(axis_t * q_t)
                elif j.type == "prismatic":
                    t_joint = axis_t * q_t

            if link.parent is None:
                w_pos = o_xyz
                w_rot = r_origin
            else:
                p_pos, p_rot = poses[link.parent]
                w_rot = p_rot @ r_origin @ r_joint
                w_pos = p_pos + p_rot @ (o_xyz + r_origin @ t_joint)
            poses[link.name] = (w_pos, w_rot)

            wv = lv @ w_rot.transpose(-1, -2) + w_pos
            all_verts.append(wv)
            all_faces.append(lf + vert_offset)
            vert_offset += wv.shape[0]

        return torch.cat(all_verts, dim=0), torch.cat(all_faces, dim=0), metas

    def forward_with_normals(
        self,
        theta: Union[torch.Tensor, dict[str, torch.Tensor]],
        q: Optional[dict[str, Union[torch.Tensor, float]]] = None,
        *,
        circle_segments: int = 24,
        height_segments: int = 2,
        probe_h: float = 1e-6,
        mesh_dtype: Optional[torch.dtype] = None,
    ) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor, dict[str, Any]]:
        """Differentiable multi-link forward pass returning split analytical B-rep normals.

        Returns `(verts, faces, normals, attr_faces, metas)` in world/model
        units, ready for `nvdiffrast` (`dr.rasterize` with `verts, faces` and
        `dr.interpolate` with `normals, rast, attr_faces`).
        """
        q_map = q or {}
        ref_t = theta if isinstance(theta, torch.Tensor) else next(iter(theta.values()))
        device = ref_t.device
        out_dtype = mesh_dtype if mesh_dtype is not None else ref_t.dtype

        poses: dict[str, tuple[torch.Tensor, torch.Tensor]] = {}
        all_verts: list[torch.Tensor] = []
        all_faces: list[torch.Tensor] = []
        all_normals: list[torch.Tensor] = []
        all_attr_faces: list[torch.Tensor] = []
        metas: dict[str, Any] = {}
        vert_offset = 0
        corner_offset = 0

        for link in self._ordered():
            link_theta = theta if isinstance(theta, torch.Tensor) else theta.get(link.name)
            if link.program is not None:
                if link_theta is None:
                    raise KeyError(f"Missing theta tensor for program-backed link {link.name!r}")
                lv, lf, ln, laf, _lfids, lmeta = link.program.forward_with_normals(
                    link_theta,
                    circle_segments=circle_segments,
                    height_segments=height_segments,
                    probe_h=probe_h,
                    mesh_dtype=out_dtype,
                )
                metas[link.name] = lmeta
            else:
                lv = torch.tensor(link.verts, device=device, dtype=out_dtype)
                lf = torch.tensor(link.faces, device=device, dtype=torch.int32)
                tri_v = lv[lf.long()]
                fn = torch.cross(tri_v[:, 1] - tri_v[:, 0], tri_v[:, 2] - tri_v[:, 0], dim=-1)
                fn = fn / fn.norm(dim=-1, keepdim=True).clamp(min=1e-12)
                ln = fn.unsqueeze(1).expand(-1, 3, -1).reshape(-1, 3)
                laf = torch.arange(lf.shape[0] * 3, device=device, dtype=torch.int32).reshape(-1, 3)

            if link.origin_xyz_fn is not None and link_theta is not None:
                o_xyz = link.origin_xyz_fn(link_theta).to(device=device, dtype=out_dtype)
            else:
                o_xyz = torch.tensor(link.origin_xyz, device=device, dtype=out_dtype)
            o_rpy = torch.tensor(link.origin_rpy, device=device, dtype=out_dtype)
            r_origin = rpy_to_matrix_torch(o_rpy)

            j = link.joint
            q_val = q_map.get(link.name, q_map.get(f"{link.name}_joint", 0.0))
            if isinstance(q_val, torch.Tensor):
                q_t = q_val.to(device=device, dtype=out_dtype)
            else:
                q_t = torch.tensor(float(q_val), device=device, dtype=out_dtype)

            r_joint = torch.eye(3, device=device, dtype=out_dtype)
            t_joint = torch.zeros(3, device=device, dtype=out_dtype)
            if link.parent is not None and j.type != "fixed":
                axis_t = torch.tensor(_unit_axis_np(j.axis), device=device, dtype=out_dtype)
                if j.type in ("revolute", "continuous"):
                    r_joint = rodrigues_matrix(axis_t * q_t)
                elif j.type == "prismatic":
                    t_joint = axis_t * q_t

            if link.parent is None:
                w_pos = o_xyz
                w_rot = r_origin
            else:
                p_pos, p_rot = poses[link.parent]
                w_rot = p_rot @ r_origin @ r_joint
                w_pos = p_pos + p_rot @ (o_xyz + r_origin @ t_joint)
            poses[link.name] = (w_pos, w_rot)

            wv = lv @ w_rot.transpose(-1, -2) + w_pos
            wn = ln @ w_rot.transpose(-1, -2)
            all_verts.append(wv)
            all_faces.append(lf + vert_offset)
            all_normals.append(wn)
            all_attr_faces.append(laf + corner_offset)
            vert_offset += wv.shape[0]
            corner_offset += wn.shape[0]

        return (
            torch.cat(all_verts, dim=0),
            torch.cat(all_faces, dim=0),
            torch.cat(all_normals, dim=0),
            torch.cat(all_attr_faces, dim=0),
            metas,
        )

    # -- queries ------------------------------------------------------------

    @property
    def links(self) -> list[Link]:
        return list(self._links.values())

    @property
    def root(self) -> Link:
        roots = [l for l in self._links.values() if l.parent is None]
        if len(roots) != 1:
            raise ValueError(f"Assembly must have exactly one root link, found {len(roots)}")
        return roots[0]

    def children(self, name: str) -> list[Link]:
        return [l for l in self._links.values() if l.parent == name]

    def inertial(self, link: Link) -> InertialSI:
        v = torch.from_numpy(link.verts * self.unit_scale)
        f = torch.from_numpy(link.faces)
        mp = mass_properties(v, f, density=link.density)
        vol = float(mp["volume"])
        if not (vol > 0.0):
            raise ValueError(f"Link {link.name!r} has non-positive or non-finite volume ({vol})")
        inert = InertialSI(
            mass=float(mp["mass"]),
            com=mp["com"].numpy(),
            inertia=mp["inertia"].numpy(),
            volume_m3=vol,
        )
        inert.principal()  # validate strictly positive finite principal moments up front
        return inert

    def origin_m(self, link: Link) -> tuple[np.ndarray, np.ndarray]:
        """Link frame in its parent frame as ``(xyz_m, quat_wxyz)``."""
        return link.origin_xyz * self.unit_scale, matrix_to_quat(rpy_to_matrix(link.origin_rpy))

    def world_pose(self, link: Link) -> tuple[np.ndarray, np.ndarray]:
        """Link frame in world as ``(xyz_m, 3x3 rotation)`` at the rest configuration."""
        xyz, q = self.origin_m(link)
        rot = quat_to_matrix(q)
        if link.parent is None:
            return xyz, rot
        p_xyz, p_rot = self.world_pose(self._links[link.parent])
        return p_xyz + p_rot @ xyz, p_rot @ rot

    def _ordered(self) -> list[Link]:
        out: list[Link] = []

        def visit(l: Link) -> None:
            out.append(l)
            for c in self.children(l.name):
                visit(c)

        visit(self.root)
        return out

    def _write_meshes(
        self,
        mesh_dir: Path,
        *,
        convex_decomposition: bool = False,
    ) -> tuple[dict[str, str], dict[str, list[str]]]:
        mesh_dir.mkdir(parents=True, exist_ok=True)
        visual_files: dict[str, str] = {}
        collision_files: dict[str, list[str]] = {}
        for link in self.links:
            pts_m = link.verts * self.unit_scale
            fname = f"{link.name}.stl"
            export_stl(pts_m, link.faces, mesh_dir / fname)
            visual_files[link.name] = fname
            if convex_decomposition:
                hulls = _decompose_convex_hulls(pts_m, link.faces)
                cfiles = []
                for idx, (hv, hf) in enumerate(hulls):
                    cf = f"{link.name}_col_{idx}.stl"
                    export_stl(hv, hf, mesh_dir / cf)
                    cfiles.append(cf)
                collision_files[link.name] = cfiles
            else:
                collision_files[link.name] = [fname]
        return visual_files, collision_files

    # -- MJCF -----------------------------------------------------------------

    def export_mjcf(
        self,
        out_dir: Union[str, Path],
        *,
        floor: bool = True,
        light: bool = True,
        timestep: float = 0.002,
        convex_decomposition: bool = False,
    ) -> Path:
        """Write ``<out_dir>/<name>.xml`` plus ``meshes/*.stl`` for MuJoCo."""
        out = Path(out_dir)
        vis_files, col_files = self._write_meshes(
            out / "meshes", convex_decomposition=convex_decomposition
        )

        root = ET.Element("mujoco", model=self.name)
        ET.SubElement(root, "compiler", angle="radian", meshdir="meshes", autolimits="true")
        ET.SubElement(root, "option", timestep=_fmt(timestep), gravity="0 0 -9.81")
        asset = ET.SubElement(root, "asset")
        for link in self.links:
            ET.SubElement(asset, "mesh", name=f"{link.name}_mesh", file=vis_files[link.name])
            if convex_decomposition:
                for idx, cf in enumerate(col_files[link.name]):
                    ET.SubElement(asset, "mesh", name=f"{link.name}_col_{idx}_mesh", file=cf)
        world = ET.SubElement(root, "worldbody")
        if light:
            ET.SubElement(world, "light", name=f"{self.name}_key", pos="0 0 3", dir="0 0 -1", directional="true")
        if floor:
            ET.SubElement(world, "geom", name="floor", type="plane", size="5 5 0.1", rgba="0.85 0.85 0.85 1")

        def emit(parent_el: ET.Element, link: Link) -> None:
            xyz, q = self.origin_m(link)
            body = ET.SubElement(parent_el, "body", name=link.name, pos=_fmt(xyz), quat=_fmt(q))
            if link.parent is None:
                if not self.fixed_base:
                    ET.SubElement(body, "freejoint", name=f"{link.name}_free")
            else:
                j = link.joint
                if j.type != "fixed":
                    attrs = {"name": f"{link.name}_joint", "pos": "0 0 0", "axis": _fmt(_unit_axis_np(j.axis))}
                    attrs["type"] = "hinge" if j.type in ("revolute", "continuous") else "slide"
                    if j.type in ("revolute", "prismatic") and j.lower is not None and j.upper is not None:
                        scale = self.unit_scale if j.type == "prismatic" else 1.0
                        attrs["range"] = _fmt([j.lower * scale, j.upper * scale])
                    if j.damping > 0.0:
                        attrs["damping"] = _fmt(j.damping)
                    ET.SubElement(body, "joint", attrs)
            inert = self.inertial(link)
            i = inert.inertia
            ET.SubElement(
                body,
                "inertial",
                pos=_fmt(inert.com),
                mass=_fmt(inert.mass),
                fullinertia=_fmt([i[0, 0], i[1, 1], i[2, 2], i[0, 1], i[0, 2], i[1, 2]]),
            )
            if convex_decomposition:
                ET.SubElement(
                    body,
                    "geom",
                    name=f"{link.name}_visual",
                    type="mesh",
                    mesh=f"{link.name}_mesh",
                    rgba=_fmt(link.color),
                    contype="0",
                    conaffinity="0",
                    density="0",
                )
                for idx in range(len(col_files[link.name])):
                    ET.SubElement(
                        body,
                        "geom",
                        name=f"{link.name}_col_{idx}",
                        type="mesh",
                        mesh=f"{link.name}_col_{idx}_mesh",
                        group="3",
                        density="0",
                    )
            else:
                ET.SubElement(
                    body,
                    "geom",
                    name=f"{link.name}_geom",
                    type="mesh",
                    mesh=f"{link.name}_mesh",
                    rgba=_fmt(link.color),
                    density="0",
                )
            for child in self.children(link.name):
                emit(body, child)

        emit(world, self.root)
        ET.indent(root, space="  ")
        path = out / f"{self.name}.xml"
        ET.ElementTree(root).write(path, encoding="utf-8", xml_declaration=False)
        return path

    # -- URDF -----------------------------------------------------------------

    def export_urdf(
        self,
        out_dir: Union[str, Path],
        *,
        convex_decomposition: bool = False,
    ) -> Path:
        """Write ``<out_dir>/<name>.urdf`` plus ``meshes/*.stl``."""
        out = Path(out_dir)
        vis_files, col_files = self._write_meshes(
            out / "meshes", convex_decomposition=convex_decomposition
        )
        robot = ET.Element("robot", name=self.name)
        mj = ET.SubElement(robot, "mujoco")
        ET.SubElement(mj, "compiler", strippath="false", discardvisual="false", fusestatic="false")

        if self.fixed_base:
            ET.SubElement(robot, "link", name="world")

        for link in self._ordered():
            el = ET.SubElement(robot, "link", name=link.name)
            inert = self.inertial(link)
            i = inert.inertia
            ie = ET.SubElement(el, "inertial")
            ET.SubElement(ie, "origin", xyz=_fmt(inert.com), rpy="0 0 0")
            ET.SubElement(ie, "mass", value=_fmt(inert.mass))
            ET.SubElement(
                ie,
                "inertia",
                ixx=_fmt(i[0, 0]),
                ixy=_fmt(i[0, 1]),
                ixz=_fmt(i[0, 2]),
                iyy=_fmt(i[1, 1]),
                iyz=_fmt(i[1, 2]),
                izz=_fmt(i[2, 2]),
            )
            vis = ET.SubElement(el, "visual")
            ET.SubElement(vis, "origin", xyz="0 0 0", rpy="0 0 0")
            geo = ET.SubElement(vis, "geometry")
            ET.SubElement(geo, "mesh", filename=f"meshes/{vis_files[link.name]}")
            mat = ET.SubElement(vis, "material", name=f"{link.name}_mat")
            ET.SubElement(mat, "color", rgba=_fmt(link.color))

            for cf in col_files[link.name]:
                col = ET.SubElement(el, "collision")
                ET.SubElement(col, "origin", xyz="0 0 0", rpy="0 0 0")
                cgeo = ET.SubElement(col, "geometry")
                ET.SubElement(cgeo, "mesh", filename=f"meshes/{cf}")

        if self.fixed_base:
            xyz, _ = self.origin_m(self.root)
            jt = ET.SubElement(robot, "joint", name=f"{self.root.name}_world_fixed", type="fixed")
            ET.SubElement(jt, "parent", link="world")
            ET.SubElement(jt, "child", link=self.root.name)
            ET.SubElement(jt, "origin", xyz=_fmt(xyz), rpy=_fmt(self.root.origin_rpy))

        for link in self._ordered():
            if link.parent is None:
                continue
            j = link.joint
            # Revolute without explicit limits maps cleanly to URDF "continuous".
            urdf_type = "continuous" if (j.type == "revolute" and j.lower is None) else j.type
            jt = ET.SubElement(robot, "joint", name=f"{link.name}_joint", type=urdf_type)
            ET.SubElement(jt, "parent", link=link.parent)
            ET.SubElement(jt, "child", link=link.name)
            ET.SubElement(jt, "origin", xyz=_fmt(link.origin_xyz * self.unit_scale), rpy=_fmt(link.origin_rpy))
            if urdf_type != "fixed":
                ET.SubElement(jt, "axis", xyz=_fmt(_unit_axis_np(j.axis)))
            if urdf_type in ("revolute", "prismatic"):
                scale = self.unit_scale if urdf_type == "prismatic" else 1.0
                if j.lower is not None and j.upper is not None:
                    lo, hi = j.lower * scale, j.upper * scale
                else:
                    # Unlimited prismatic slide in URDF requires numeric bounds; use ±1e6 m (never ±pi*unit_scale!).
                    lo, hi = -1e6, 1e6
                ET.SubElement(jt, "limit", lower=_fmt(lo), upper=_fmt(hi), effort=_fmt(j.effort), velocity=_fmt(j.velocity))
            if j.damping > 0.0 and urdf_type != "fixed":
                ET.SubElement(jt, "dynamics", damping=_fmt(j.damping))

        ET.indent(robot, space="  ")
        path = out / f"{self.name}.urdf"
        ET.ElementTree(robot).write(path, encoding="utf-8", xml_declaration=True)
        return path

    # -- OpenUSD + UsdPhysics -------------------------------------------------

    def export_usd(
        self,
        path: Union[str, Path],
        *,
        collision_approximation: str = "convexHull",
        include_scene: bool = False,
        convex_decomposition: bool = False,
        crease_deg: float = 30.0,
    ) -> Path:
        """Write a composable OpenUSD stage with UsdPhysics rigid bodies, mass, collision, and joints.

        - `include_scene=False` by default so referencing multiple exported assets
          into an Isaac Sim stage never injects duplicate `PhysicsScene` prims.
        - Single static parts (`fixed_base=True` and no joints) emit a static
          collider without a degenerate 0-DoF articulation.
        - Fixed-base articulated assemblies anchor the root link via a `FixedJoint`
          with `body0 = /<name>` (`defaultPrim`) so referencing the asset at a
          non-origin parent Xform never snaps it back to `(0, 0, 0)`.
        - Emits `UsdGeom.Mesh.extent`, crease-aware normals, `displayOpacity`,
          and `UsdPhysics.DriveAPI` damping/effort.
        """
        from pxr import Gf, Sdf, Usd, UsdGeom, UsdPhysics, Vt  # type: ignore[import-not-found]

        out = Path(path)
        out.parent.mkdir(parents=True, exist_ok=True)
        if out.exists():
            out.unlink()
        stage = Usd.Stage.CreateNew(str(out))
        UsdGeom.SetStageUpAxis(stage, UsdGeom.Tokens.z)
        UsdGeom.SetStageMetersPerUnit(stage, 1.0)
        UsdPhysics.SetStageKilogramsPerUnit(stage, 1.0)

        root_path = Sdf.Path(f"/{self.name}")
        root_xf = UsdGeom.Xform.Define(stage, root_path)
        stage.SetDefaultPrim(root_xf.GetPrim())

        if include_scene:
            scene = UsdPhysics.Scene.Define(stage, Sdf.Path("/PhysicsScene"))
            scene.CreateGravityDirectionAttr().Set(Gf.Vec3f(0.0, 0.0, -1.0))
            scene.CreateGravityMagnitudeAttr().Set(9.81)

        has_joints = any(l.parent is not None for l in self.links)
        is_static_single = self.fixed_base and not has_joints
        if has_joints:
            UsdPhysics.ArticulationRootAPI.Apply(root_xf.GetPrim())

        def quatf(q: np.ndarray) -> Any:
            return Gf.Quatf(float(q[0]), Gf.Vec3f(float(q[1]), float(q[2]), float(q[3])))

        def populate_mesh(mesh_prim: Any, pts_m: np.ndarray, faces_i: np.ndarray, *, with_normals: bool) -> None:
            mesh_prim.CreatePointsAttr(
                Vt.Vec3fArray([Gf.Vec3f(float(p[0]), float(p[1]), float(p[2])) for p in pts_m])
            )
            mesh_prim.CreateFaceVertexCountsAttr(Vt.IntArray([3] * len(faces_i)))
            mesh_prim.CreateFaceVertexIndicesAttr(Vt.IntArray([int(i) for i in faces_i.reshape(-1)]))
            mesh_prim.CreateSubdivisionSchemeAttr().Set(UsdGeom.Tokens.none)
            lo = pts_m.min(axis=0)
            hi = pts_m.max(axis=0)
            mesh_prim.CreateExtentAttr(
                Vt.Vec3fArray([Gf.Vec3f(float(lo[0]), float(lo[1]), float(lo[2])), Gf.Vec3f(float(hi[0]), float(hi[1]), float(hi[2]))])
            )
            if with_normals:
                fv_n = _creased_facevarying_normals(pts_m, faces_i, crease_deg=crease_deg)
                mesh_prim.CreateNormalsAttr(
                    Vt.Vec3fArray([Gf.Vec3f(float(n[0]), float(n[1]), float(n[2])) for n in fv_n])
                )
                mesh_prim.SetNormalsInterpolation(UsdGeom.Tokens.faceVarying)

        link_paths: dict[str, Sdf.Path] = {}
        for link in self._ordered():
            lp = root_path.AppendChild(link.name)
            link_paths[link.name] = lp
            xf = UsdGeom.Xform.Define(stage, lp)
            w_xyz, w_rot = self.world_pose(link)
            wq = matrix_to_quat(w_rot)
            xf.AddTranslateOp().Set(Gf.Vec3d(*map(float, w_xyz)))
            xf.AddOrientOp().Set(quatf(wq))

            prim = xf.GetPrim()
            if not is_static_single:
                UsdPhysics.RigidBodyAPI.Apply(prim)
                inert = self.inertial(link)
                evals, evecs = inert.principal()
                pq = matrix_to_quat(evecs)
                mass_api = UsdPhysics.MassAPI.Apply(prim)
                mass_api.CreateMassAttr().Set(float(inert.mass))
                mass_api.CreateCenterOfMassAttr().Set(Gf.Vec3f(*map(float, inert.com)))
                mass_api.CreateDiagonalInertiaAttr().Set(Gf.Vec3f(*map(float, evals)))
                mass_api.CreatePrincipalAxesAttr().Set(quatf(pq))

            pts = link.verts * self.unit_scale
            if convex_decomposition:
                vis_mesh = UsdGeom.Mesh.Define(stage, lp.AppendChild("visual"))
                populate_mesh(vis_mesh, pts, link.faces, with_normals=True)
                vis_mesh.CreateDisplayColorAttr(Vt.Vec3fArray([Gf.Vec3f(*link.color[:3])]))
                if link.color[3] < 1.0:
                    vis_mesh.CreateDisplayOpacityAttr(Vt.FloatArray([float(link.color[3])]))
                hulls = _decompose_convex_hulls(pts, link.faces)
                for idx, (hv, hf) in enumerate(hulls):
                    cmesh = UsdGeom.Mesh.Define(stage, lp.AppendChild(f"collision_{idx}"))
                    populate_mesh(cmesh, hv, hf, with_normals=False)
                    cmesh.CreatePurposeAttr().Set(UsdGeom.Tokens.guide)
                    UsdPhysics.CollisionAPI.Apply(cmesh.GetPrim())
                    UsdPhysics.MeshCollisionAPI.Apply(cmesh.GetPrim()).CreateApproximationAttr().Set("convexHull")
            else:
                mesh = UsdGeom.Mesh.Define(stage, lp.AppendChild("geom"))
                populate_mesh(mesh, pts, link.faces, with_normals=True)
                mesh.CreateDisplayColorAttr(Vt.Vec3fArray([Gf.Vec3f(*link.color[:3])]))
                if link.color[3] < 1.0:
                    mesh.CreateDisplayOpacityAttr(Vt.FloatArray([float(link.color[3])]))
                UsdPhysics.CollisionAPI.Apply(mesh.GetPrim())
                UsdPhysics.MeshCollisionAPI.Apply(mesh.GetPrim()).CreateApproximationAttr().Set(collision_approximation)

        if has_joints:
            joints_path = root_path.AppendChild("joints")
            UsdGeom.Scope.Define(stage, joints_path)

            if self.fixed_base:
                root = self.root
                w_xyz, w_rot = self.world_pose(root)
                fj = UsdPhysics.FixedJoint.Define(stage, joints_path.AppendChild(f"{root.name}_root_fixed"))
                # Anchor to defaultPrim Xform (static frame) instead of world so referencing
                # the asset at a non-origin parent Xform never snaps back to (0, 0, 0).
                fj.CreateBody0Rel().SetTargets([root_path])
                fj.CreateBody1Rel().SetTargets([link_paths[root.name]])
                fj.CreateLocalPos0Attr().Set(Gf.Vec3f(*map(float, w_xyz)))
                fj.CreateLocalRot0Attr().Set(quatf(matrix_to_quat(w_rot)))
                fj.CreateLocalPos1Attr().Set(Gf.Vec3f(0.0, 0.0, 0.0))
                fj.CreateLocalRot1Attr().Set(Gf.Quatf(1.0, Gf.Vec3f(0.0, 0.0, 0.0)))

            for link in self._ordered():
                if link.parent is None:
                    continue
                j = link.joint
                jp = joints_path.AppendChild(f"{link.name}_joint")
                xyz, q_origin = self.origin_m(link)
                q_axis = quat_x_to(j.axis) if j.type != "fixed" else np.array([1.0, 0.0, 0.0, 0.0])
                drive_type: Optional[str] = None
                if j.type in ("revolute", "continuous"):
                    uj = UsdPhysics.RevoluteJoint.Define(stage, jp)
                    uj.CreateAxisAttr().Set(UsdPhysics.Tokens.x)
                    drive_type = "angular"
                    if j.type == "revolute" and j.lower is not None and j.upper is not None:
                        uj.CreateLowerLimitAttr().Set(float(math.degrees(j.lower)))
                        uj.CreateUpperLimitAttr().Set(float(math.degrees(j.upper)))
                elif j.type == "prismatic":
                    uj = UsdPhysics.PrismaticJoint.Define(stage, jp)
                    uj.CreateAxisAttr().Set(UsdPhysics.Tokens.x)
                    drive_type = "linear"
                    if j.lower is not None and j.upper is not None:
                        uj.CreateLowerLimitAttr().Set(float(j.lower * self.unit_scale))
                        uj.CreateUpperLimitAttr().Set(float(j.upper * self.unit_scale))
                else:
                    uj = UsdPhysics.FixedJoint.Define(stage, jp)
                uj.CreateBody0Rel().SetTargets([link_paths[link.parent]])
                uj.CreateBody1Rel().SetTargets([link_paths[link.name]])
                uj.CreateLocalPos0Attr().Set(Gf.Vec3f(*map(float, xyz)))
                uj.CreateLocalRot0Attr().Set(quatf(quat_mul(q_origin, q_axis)))
                uj.CreateLocalPos1Attr().Set(Gf.Vec3f(0.0, 0.0, 0.0))
                uj.CreateLocalRot1Attr().Set(quatf(q_axis))
                if drive_type is not None and j.damping > 0.0:
                    drive = UsdPhysics.DriveAPI.Apply(uj.GetPrim(), drive_type)
                    drive.CreateTypeAttr().Set("force")
                    drive.CreateStiffnessAttr().Set(0.0)
                    drive.CreateDampingAttr().Set(float(j.damping))
                    drive.CreateMaxForceAttr().Set(float(j.effort))

        stage.GetRootLayer().Save()
        return out

    # -- STEP -----------------------------------------------------------------

    def export_step(self, out_dir: Union[str, Path]) -> list[Path]:
        """Write one exact B-rep STEP file per program-backed link (millimetre assemblies)."""
        if abs(self.unit_scale - 1e-3) > 1e-12:
            raise ValueError(
                f"STEP export emits SI_UNIT(.MILLI.,.METRE.) and requires unit_scale=1e-3, "
                f"got unit_scale={self.unit_scale}"
            )
        out = Path(out_dir)
        paths = []
        for link in self.links:
            if link.program is not None and link.theta is not None:
                paths.append(link.program.export_step(link.theta, out / f"{link.name}.step"))
        return paths

    def export_all(
        self,
        out_dir: Union[str, Path],
        *,
        collision_approximation: str = "convexHull",
        convex_decomposition: bool = False,
        include_scene: bool = False,
        floor: bool = True,
        light: bool = True,
    ) -> dict[str, Any]:
        out = Path(out_dir)
        return {
            "usd": self.export_usd(
                out / f"{self.name}.usda",
                collision_approximation=collision_approximation,
                include_scene=include_scene,
                convex_decomposition=convex_decomposition,
            ),
            "mjcf": self.export_mjcf(
                out,
                floor=floor,
                light=light,
                convex_decomposition=convex_decomposition,
            ),
            "urdf": self.export_urdf(out, convex_decomposition=convex_decomposition),
            "step": self.export_step(out / "step"),
        }


def export_part(
    program: CompiledProgram,
    out_dir: Union[str, Path],
    *,
    name: str = "part",
    theta: Optional[Union[torch.Tensor, Sequence[float]]] = None,
    density: float = 1000.0,
    fixed_base: bool = False,
    origin_xyz: Sequence[float] = (0.0, 0.0, 0.0),
    color: tuple[float, float, float, float] = (0.7, 0.7, 0.75, 1.0),
    collision_approximation: str = "convexHull",
    convex_decomposition: bool = False,
) -> dict[str, Any]:
    """Export a single CAD part as USD + MJCF + URDF + STEP (free-floating by default)."""
    asm = Assembly(name, fixed_base=fixed_base)
    asm.add_link(name, program, theta=theta, density=density, origin_xyz=origin_xyz, color=color)
    return asm.export_all(
        out_dir,
        collision_approximation=collision_approximation,
        convex_decomposition=convex_decomposition,
    )


# ---------------------------------------------------------------------------
# Validation
# ---------------------------------------------------------------------------


def validate_mjcf(path: Union[str, Path], *, steps: int = 500) -> dict[str, Any]:
    """Compile with MuJoCo, simulate ``steps`` frames, and report basic health checks."""
    import mujoco  # type: ignore[import-not-found]

    model = mujoco.MjModel.from_xml_path(str(path))
    data = mujoco.MjData(model)
    mujoco.mj_forward(model, data)
    q0 = data.qpos.copy()
    finite = True
    for _ in range(steps):
        mujoco.mj_step(model, data)
        if not (np.all(np.isfinite(data.qpos)) and np.all(np.isfinite(data.qvel))):
            finite = False
            break
    body_mass = {model.body(i).name: float(model.body_mass[i]) for i in range(model.nbody)}
    return {
        "nbody": int(model.nbody),
        "njnt": int(model.njnt),
        "ngeom": int(model.ngeom),
        "total_mass": float(sum(body_mass.values())),
        "body_mass": body_mass,
        "body_inertia": {model.body(i).name: model.body_inertia[i].copy() for i in range(model.nbody)},
        "qpos0": q0,
        "qpos": data.qpos.copy(),
        "finite": finite,
        "model": model,
        "data": data,
    }


def validate_usd(path: Union[str, Path]) -> dict[str, Any]:
    """Open the stage and check UsdPhysics content, mesh extents, inertia, and joint poses."""
    from pxr import Gf, Usd, UsdGeom, UsdPhysics  # type: ignore[import-not-found]

    stage = Usd.Stage.Open(str(path))
    issues: list[str] = []
    bodies, joints, masses = [], [], {}
    xcache = UsdGeom.XformCache()

    def _quat_to_np(q: Any) -> np.ndarray:
        im = q.GetImaginary()
        return np.array([float(q.GetReal()), float(im[0]), float(im[1]), float(im[2])], dtype=np.float64)

    for prim in stage.Traverse():
        if prim.IsA(UsdGeom.Mesh):
            ext = UsdGeom.Mesh(prim).GetExtentAttr().Get()
            if ext is None or len(ext) != 2:
                issues.append(f"{prim.GetPath()} missing UsdGeom.Mesh extent")
        if prim.HasAPI(UsdPhysics.RigidBodyAPI):
            bodies.append(prim)
            mass_api = UsdPhysics.MassAPI(prim)
            m = mass_api.GetMassAttr().Get()
            masses[prim.GetName()] = float(m) if m is not None else 0.0
            if not m or m <= 0.0:
                issues.append(f"{prim.GetPath()} has no positive mass")
            diag = mass_api.GetDiagonalInertiaAttr().Get()
            if diag is None or min(float(diag[0]), float(diag[1]), float(diag[2])) <= 0.0:
                issues.append(f"{prim.GetPath()} has non-positive diagonalInertia: {diag}")
            has_col = any(c.HasAPI(UsdPhysics.CollisionAPI) for c in prim.GetChildren())
            if not has_col:
                issues.append(f"{prim.GetPath()} has no collision geometry")
        if prim.IsA(UsdPhysics.Joint):
            joints.append(prim)
            j = UsdPhysics.Joint(prim)
            b0 = j.GetBody0Rel().GetTargets()
            b1 = j.GetBody1Rel().GetTargets()
            if not b1:
                issues.append(f"{prim.GetPath()} has no body1")
                continue

            def world_frame(body_targets: list, local_pos: Any, local_rot: Any) -> tuple[Gf.Vec3d, np.ndarray]:
                lp = Gf.Vec3d(*local_pos)
                lr = quat_to_matrix(_quat_to_np(local_rot))
                if not body_targets:
                    return lp, lr
                xf = xcache.GetLocalToWorldTransform(stage.GetPrimAtPath(body_targets[0]))
                # GfMatrix4d uses row-vector convention: rotation matrix for column vectors is transpose.
                rot_b = np.array(xf.ExtractRotationMatrix(), dtype=np.float64).T
                return xf.Transform(lp), rot_b @ lr

            p0, r0 = world_frame(b0, j.GetLocalPos0Attr().Get(), j.GetLocalRot0Attr().Get())
            p1, r1 = world_frame(b1, j.GetLocalPos1Attr().Get(), j.GetLocalRot1Attr().Get())
            if (p0 - p1).GetLength() > 1e-6:
                issues.append(f"{prim.GetPath()} joint origins disagree by {(p0 - p1).GetLength():.3g} m")
            rot_err = float(np.linalg.norm(r0 - r1))
            if rot_err > 1e-4:
                issues.append(f"{prim.GetPath()} joint orientations disagree by {rot_err:.3g}")
    root = stage.GetDefaultPrim()
    return {
        "rigid_bodies": len(bodies),
        "joints": len(joints),
        "masses": masses,
        "articulation_root": bool(root and root.HasAPI(UsdPhysics.ArticulationRootAPI)),
        "meters_per_unit": float(UsdGeom.GetStageMetersPerUnit(stage)),
        "up_axis": str(UsdGeom.GetStageUpAxis(stage)),
        "issues": issues,
    }

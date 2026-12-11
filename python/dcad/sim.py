"""Simulator-native asset export: OpenUSD + UsdPhysics (Isaac), MJCF (MuJoCo), URDF.

Geometry comes from exact B-rep tessellations in model units (millimetres by
default) and is written in SI metres. Mass, centre of mass, and the full
inertia tensor are integrated from the closed B-rep mesh with the divergence
theorem (the same integrals as ``vcad_kernel_diff::mass_properties``), so a
hollow cup gets a hollow cup's inertia instead of a convex-hull guess. The
PyTorch implementation, :func:`mass_properties`, is differentiable, so CAD
parameters can also be optimized against physical targets (mass, balance
point, inertia).

Kinematics follow URDF conventions: each link has a frame; a non-root link's
frame is placed in its parent's frame by ``origin_xyz`` / ``origin_rpy``; the
joint sits at the child frame origin with ``axis`` expressed in the child
frame; link geometry is expressed in the link frame.
"""

from __future__ import annotations

import math
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Literal, Optional, Sequence, Union

import numpy as np
import torch

from .cad import CompiledProgram
from .export import export_stl

JointType = Literal["fixed", "revolute", "continuous", "prismatic"]


# ---------------------------------------------------------------------------
# Mass properties
# ---------------------------------------------------------------------------


def mass_properties(
    verts: torch.Tensor,
    faces: torch.Tensor,
    density: float = 1.0,
) -> dict[str, torch.Tensor]:
    """Differentiable mass properties of a closed, outward-wound triangle mesh.

    Args:
        verts: ``(N, 3)`` vertex positions (any length unit ``L``).
        faces: ``(M, 3)`` triangle indices.
        density: mass per ``L^3``.

    Returns:
        ``volume`` (L^3), ``mass``, ``com`` (3,), ``inertia_origin`` (3, 3), and
        ``inertia`` (3, 3) about the centre of mass, all as tensors that carry
        gradients back to ``verts`` (and through :class:`BRepDiffFunction` to
        CAD parameters).
    """
    f = faces.long()
    a, b, c = verts[f[:, 0]], verts[f[:, 1]], verts[f[:, 2]]
    det = (a * torch.cross(b, c, dim=-1)).sum(dim=-1)
    volume = det.sum() / 6.0
    s = a + b + c
    first = (det[:, None] * s).sum(dim=0) / 24.0

    def outer(x: torch.Tensor) -> torch.Tensor:
        return x[:, :, None] * x[:, None, :]

    second = (det[:, None, None] * (outer(a) + outer(b) + outer(c) + outer(s))).sum(dim=0) / 120.0
    second = density * second
    mass = density * volume
    com = first / volume
    eye = torch.eye(3, dtype=verts.dtype, device=verts.device)
    inertia_origin = torch.trace(second) * eye - second
    inertia = inertia_origin - mass * (torch.dot(com, com) * eye - torch.outer(com, com))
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
        evals, evecs = np.linalg.eigh(self.inertia)
        if np.linalg.det(evecs) < 0.0:
            evecs[:, 0] = -evecs[:, 0]
        return evals, evecs


# ---------------------------------------------------------------------------
# Small rotation helpers (quaternions are (w, x, y, z))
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
    a = np.asarray(axis, dtype=np.float64)
    a = a / np.linalg.norm(a)
    d = float(a[0])
    if d < -1.0 + 1e-12:
        return np.array([0.0, 0.0, 0.0, 1.0])  # 180 deg about Z
    q = np.array([1.0 + d, 0.0, -a[2], a[1]])
    return q / np.linalg.norm(q)


def _fmt(v: Union[float, Sequence[float]]) -> str:
    if isinstance(v, (int, float, np.floating)):
        return f"{float(v):.9g}"
    return " ".join(f"{float(x):.9g}" for x in v)


# ---------------------------------------------------------------------------
# Assembly model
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


@dataclass
class Link:
    name: str
    verts: np.ndarray  # (N, 3) model units, link frame
    faces: np.ndarray  # (M, 3) int
    density: float  # kg / m^3
    parent: Optional[str] = None
    origin_xyz: np.ndarray = field(default_factory=lambda: np.zeros(3))  # model units, in parent frame
    origin_rpy: np.ndarray = field(default_factory=lambda: np.zeros(3))  # radians
    joint: Joint = field(default_factory=Joint)
    color: tuple[float, float, float, float] = (0.7, 0.7, 0.75, 1.0)
    program: Optional[CompiledProgram] = None
    theta: Optional[list[float]] = None


class Assembly:
    """A kinematic tree of B-rep parts with joints, exportable to USD / MJCF / URDF.

    Args:
        name: model / robot name.
        unit_scale: metres per model unit (``1e-3`` for millimetre models).
        fixed_base: weld the root link to the world (otherwise it floats).
    """

    def __init__(self, name: str, *, unit_scale: float = 1e-3, fixed_base: bool = True) -> None:
        self.name = name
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
        origin_xyz: Sequence[float] = (0.0, 0.0, 0.0),
        origin_rpy: Sequence[float] = (0.0, 0.0, 0.0),
        joint: Optional[Joint] = None,
        color: tuple[float, float, float, float] = (0.7, 0.7, 0.75, 1.0),
        circle_segments: int = 32,
        height_segments: int = 2,
    ) -> Link:
        """Add a link from a compiled CAD program (tessellated at ``theta``) or a ``(verts, faces)`` pair."""
        if name in self._links:
            raise ValueError(f"Duplicate link name {name!r}")
        if not name.replace("_", "").isalnum():
            raise ValueError(f"Link name {name!r} must be alphanumeric/underscore")
        if parent is not None and parent not in self._links:
            raise ValueError(f"Parent link {parent!r} must be added before {name!r}")
        if parent is None and any(l.parent is None for l in self._links.values()):
            raise ValueError("Assembly already has a root link; give this link a parent")

        program: Optional[CompiledProgram] = None
        theta_list: Optional[list[float]] = None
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
            origin_xyz=np.asarray(origin_xyz, dtype=np.float64),
            origin_rpy=np.asarray(origin_rpy, dtype=np.float64),
            joint=joint,
            color=tuple(float(c) for c in color),  # type: ignore[arg-type]
            program=program,
            theta=theta_list,
        )
        self._links[name] = link
        return link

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
        if float(mp["volume"]) <= 0.0:
            raise ValueError(f"Link {link.name!r} has non-positive volume (open or inside-out mesh)")
        return InertialSI(
            mass=float(mp["mass"]),
            com=mp["com"].numpy(),
            inertia=mp["inertia"].numpy(),
            volume_m3=float(mp["volume"]),
        )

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

    def _write_meshes(self, mesh_dir: Path) -> dict[str, str]:
        mesh_dir.mkdir(parents=True, exist_ok=True)
        files: dict[str, str] = {}
        for link in self.links:
            fname = f"{link.name}.stl"
            export_stl(link.verts * self.unit_scale, link.faces, mesh_dir / fname)
            files[link.name] = fname
        return files

    # -- MJCF -----------------------------------------------------------------

    def export_mjcf(self, out_dir: Union[str, Path], *, floor: bool = True, timestep: float = 0.002) -> Path:
        """Write ``<out_dir>/<name>.xml`` plus ``meshes/*.stl`` for MuJoCo."""
        out = Path(out_dir)
        files = self._write_meshes(out / "meshes")

        root = ET.Element("mujoco", model=self.name)
        ET.SubElement(root, "compiler", angle="radian", meshdir="meshes", autolimits="true")
        ET.SubElement(root, "option", timestep=_fmt(timestep), gravity="0 0 -9.81")
        asset = ET.SubElement(root, "asset")
        for link in self.links:
            ET.SubElement(asset, "mesh", name=f"{link.name}_mesh", file=files[link.name])
        world = ET.SubElement(root, "worldbody")
        ET.SubElement(world, "light", name="key", pos="0 0 3", dir="0 0 -1", directional="true")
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
                    attrs = {"name": f"{link.name}_joint", "pos": "0 0 0", "axis": _fmt(np.asarray(j.axis) / np.linalg.norm(j.axis))}
                    if j.type in ("revolute", "continuous"):
                        attrs["type"] = "hinge"
                    else:
                        attrs["type"] = "slide"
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

    def export_urdf(self, out_dir: Union[str, Path]) -> Path:
        """Write ``<out_dir>/<name>.urdf`` plus ``meshes/*.stl``."""
        out = Path(out_dir)
        files = self._write_meshes(out / "meshes")
        robot = ET.Element("robot", name=self.name)
        # MuJoCo URDF loader hints (ignored by other loaders). Mesh filenames
        # are already relative to the URDF file, so no meshdir here.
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
            for tag in ("visual", "collision"):
                g = ET.SubElement(el, tag)
                ET.SubElement(g, "origin", xyz="0 0 0", rpy="0 0 0")
                geo = ET.SubElement(g, "geometry")
                ET.SubElement(geo, "mesh", filename=f"meshes/{files[link.name]}")
                if tag == "visual":
                    mat = ET.SubElement(g, "material", name=f"{link.name}_mat")
                    ET.SubElement(mat, "color", rgba=_fmt(link.color))

        if self.fixed_base:
            xyz, q = self.origin_m(self.root)
            jt = ET.SubElement(robot, "joint", name=f"{self.root.name}_world_fixed", type="fixed")
            ET.SubElement(jt, "parent", link="world")
            ET.SubElement(jt, "child", link=self.root.name)
            ET.SubElement(jt, "origin", xyz=_fmt(xyz), rpy=_fmt(self.root.origin_rpy))

        for link in self._ordered():
            if link.parent is None:
                continue
            j = link.joint
            jt = ET.SubElement(robot, "joint", name=f"{link.name}_joint", type=j.type)
            ET.SubElement(jt, "parent", link=link.parent)
            ET.SubElement(jt, "child", link=link.name)
            ET.SubElement(jt, "origin", xyz=_fmt(link.origin_xyz * self.unit_scale), rpy=_fmt(link.origin_rpy))
            if j.type != "fixed":
                ET.SubElement(jt, "axis", xyz=_fmt(np.asarray(j.axis) / np.linalg.norm(j.axis)))
            if j.type in ("revolute", "prismatic"):
                scale = self.unit_scale if j.type == "prismatic" else 1.0
                lo = (j.lower if j.lower is not None else -math.pi) * scale
                hi = (j.upper if j.upper is not None else math.pi) * scale
                ET.SubElement(jt, "limit", lower=_fmt(lo), upper=_fmt(hi), effort=_fmt(j.effort), velocity=_fmt(j.velocity))
            if j.damping > 0.0 and j.type != "fixed":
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
    ) -> Path:
        """Write an OpenUSD stage with UsdPhysics rigid bodies, mass, collision, and joints.

        Layout (Isaac Sim / USDCraft friendly): ``/<name>`` is the default prim
        and articulation root; every link is a sibling rigid-body ``Xform``
        under it with its world rest pose; joints live under ``/<name>/joints``.
        Units are metres and kilograms, Z up.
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

        scene = UsdPhysics.Scene.Define(stage, root_path.AppendChild("PhysicsScene"))
        scene.CreateGravityDirectionAttr().Set(Gf.Vec3f(0.0, 0.0, -1.0))
        scene.CreateGravityMagnitudeAttr().Set(9.81)

        has_joints = any(l.parent is not None for l in self.links)
        if has_joints or self.fixed_base:
            UsdPhysics.ArticulationRootAPI.Apply(root_xf.GetPrim())

        link_paths: dict[str, Sdf.Path] = {}
        for link in self._ordered():
            lp = root_path.AppendChild(link.name)
            link_paths[link.name] = lp
            xf = UsdGeom.Xform.Define(stage, lp)
            w_xyz, w_rot = self.world_pose(link)
            wq = matrix_to_quat(w_rot)
            xf.AddTranslateOp().Set(Gf.Vec3d(*map(float, w_xyz)))
            xf.AddOrientOp().Set(Gf.Quatf(float(wq[0]), Gf.Vec3f(float(wq[1]), float(wq[2]), float(wq[3]))))

            prim = xf.GetPrim()
            UsdPhysics.RigidBodyAPI.Apply(prim)
            inert = self.inertial(link)
            evals, evecs = inert.principal()
            pq = matrix_to_quat(evecs)
            mass_api = UsdPhysics.MassAPI.Apply(prim)
            mass_api.CreateMassAttr().Set(float(inert.mass))
            mass_api.CreateCenterOfMassAttr().Set(Gf.Vec3f(*map(float, inert.com)))
            mass_api.CreateDiagonalInertiaAttr().Set(Gf.Vec3f(*map(float, evals)))
            mass_api.CreatePrincipalAxesAttr().Set(Gf.Quatf(float(pq[0]), Gf.Vec3f(float(pq[1]), float(pq[2]), float(pq[3]))))

            mesh = UsdGeom.Mesh.Define(stage, lp.AppendChild("geom"))
            pts = link.verts * self.unit_scale
            mesh.CreatePointsAttr(Vt.Vec3fArray([Gf.Vec3f(float(p[0]), float(p[1]), float(p[2])) for p in pts]))
            mesh.CreateFaceVertexCountsAttr(Vt.IntArray([3] * len(link.faces)))
            mesh.CreateFaceVertexIndicesAttr(Vt.IntArray([int(i) for i in link.faces.reshape(-1)]))
            mesh.CreateSubdivisionSchemeAttr().Set(UsdGeom.Tokens.none)
            mesh.CreateDisplayColorAttr(Vt.Vec3fArray([Gf.Vec3f(*link.color[:3])]))
            UsdPhysics.CollisionAPI.Apply(mesh.GetPrim())
            UsdPhysics.MeshCollisionAPI.Apply(mesh.GetPrim()).CreateApproximationAttr().Set(collision_approximation)

        joints_path = root_path.AppendChild("joints")
        UsdGeom.Scope.Define(stage, joints_path)

        def quatf(q: np.ndarray) -> Any:
            return Gf.Quatf(float(q[0]), Gf.Vec3f(float(q[1]), float(q[2]), float(q[3])))

        if self.fixed_base:
            root = self.root
            w_xyz, w_rot = self.world_pose(root)
            fj = UsdPhysics.FixedJoint.Define(stage, joints_path.AppendChild(f"{root.name}_world_fixed"))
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
            if j.type in ("revolute", "continuous"):
                uj = UsdPhysics.RevoluteJoint.Define(stage, jp)
                uj.CreateAxisAttr().Set(UsdPhysics.Tokens.x)
                if j.type == "revolute" and j.lower is not None and j.upper is not None:
                    uj.CreateLowerLimitAttr().Set(float(math.degrees(j.lower)))
                    uj.CreateUpperLimitAttr().Set(float(math.degrees(j.upper)))
            elif j.type == "prismatic":
                uj = UsdPhysics.PrismaticJoint.Define(stage, jp)
                uj.CreateAxisAttr().Set(UsdPhysics.Tokens.x)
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

        stage.GetRootLayer().Save()
        return out

    # -- STEP -----------------------------------------------------------------

    def export_step(self, out_dir: Union[str, Path]) -> list[Path]:
        """Write one exact B-rep STEP file per program-backed link (in its link frame)."""
        out = Path(out_dir)
        paths = []
        for link in self.links:
            if link.program is not None and link.theta is not None:
                paths.append(link.program.export_step(link.theta, out / f"{link.name}.step"))
        return paths

    def export_all(self, out_dir: Union[str, Path]) -> dict[str, Any]:
        out = Path(out_dir)
        return {
            "usd": self.export_usd(out / f"{self.name}.usda"),
            "mjcf": self.export_mjcf(out),
            "urdf": self.export_urdf(out),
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
) -> dict[str, Any]:
    """Export a single CAD part as USD + MJCF + URDF + STEP (free-floating by default)."""
    asm = Assembly(name, fixed_base=fixed_base)
    asm.add_link(name, program, theta=theta, density=density, origin_xyz=origin_xyz, color=color)
    return asm.export_all(out_dir)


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
    """Open the stage and check UsdPhysics content and joint-frame consistency."""
    from pxr import Gf, Usd, UsdGeom, UsdPhysics  # type: ignore[import-not-found]

    stage = Usd.Stage.Open(str(path))
    issues: list[str] = []
    bodies, joints, masses = [], [], {}
    xcache = UsdGeom.XformCache()
    for prim in stage.Traverse():
        if prim.HasAPI(UsdPhysics.RigidBodyAPI):
            bodies.append(prim)
            m = UsdPhysics.MassAPI(prim).GetMassAttr().Get()
            masses[prim.GetName()] = float(m) if m is not None else 0.0
            if not m or m <= 0.0:
                issues.append(f"{prim.GetPath()} has no positive mass")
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

            def world_point(body_targets: list, local_pos: Any) -> Gf.Vec3d:
                lp = Gf.Vec3d(*local_pos)
                if not body_targets:
                    return lp
                m = xcache.GetLocalToWorldTransform(stage.GetPrimAtPath(body_targets[0]))
                return m.Transform(lp)

            p0 = world_point(b0, j.GetLocalPos0Attr().Get())
            p1 = world_point(b1, j.GetLocalPos1Attr().Get())
            if (p0 - p1).GetLength() > 1e-6:
                issues.append(f"{prim.GetPath()} joint frames disagree by {(p0 - p1).GetLength():.3g} m")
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

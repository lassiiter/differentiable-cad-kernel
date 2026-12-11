"""Pythonic parametric CAD builder API compiling to native Rust `dcad-core` DAGs."""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Optional, Sequence

import torch

from . import _dcad
from .autograd import BRepDiffFunction, BRepDiffNormalsFunction, CaptureMeta
from .expr import Expr, ScalarLike, as_expr

_VALID_OPEN_FACE_KEYS = frozenset({"name", "point", "normal"})


def _vec3_dict(v: Sequence[ScalarLike], *, owner: Any) -> list[dict[str, Any]]:
    if len(v) != 3:
        raise ValueError(f"Expected 3-vector, got length {len(v)}")
    return [
        as_expr(v[0], owner=owner).to_dict(),
        as_expr(v[1], owner=owner).to_dict(),
        as_expr(v[2], owner=owner).to_dict(),
    ]


def _profile_dict(
    points: Sequence[Sequence[ScalarLike]],
    *,
    owner: Any,
    origin: Sequence[ScalarLike] = (0.0, 0.0, 0.0),
    x_dir: Sequence[ScalarLike] = (1.0, 0.0, 0.0),
    y_dir: Sequence[ScalarLike] = (0.0, 1.0, 0.0),
) -> dict[str, Any]:
    if len(points) < 3:
        raise ValueError("Sketch profile requires at least 3 2D points")
    return {
        "origin": _vec3_dict(origin, owner=owner),
        "x_dir": _vec3_dict(x_dir, owner=owner),
        "y_dir": _vec3_dict(y_dir, owner=owner),
        "points": [
            [as_expr(p[0], owner=owner).to_dict(), as_expr(p[1], owner=owner).to_dict()]
            for p in points
        ],
    }


@dataclass(frozen=True)
class ParamSpec:
    """Metadata for one scalar design parameter of a `Model`."""

    name: str
    index: int
    init: float
    bounds: Optional[tuple[float, float]] = None


class SolidRef:
    """Immutable handle to a CAD solid node inside a `Model` DAG."""

    def __init__(self, model: "Model", node_id: int) -> None:
        self._model = model
        self._node_id = node_id

    @property
    def node_id(self) -> int:
        return self._node_id

    def _check_same_model(self, other: "SolidRef") -> None:
        if not isinstance(other, SolidRef) or other._model is not self._model:
            raise ValueError("Boolean operands must belong to the same dcad.Model")

    def _expr(self, val: ScalarLike) -> dict[str, Any]:
        return as_expr(val, owner=self._model).to_dict()

    def union(self, other: "SolidRef") -> "SolidRef":
        """Exact B-rep Boolean union (`self | other`)."""
        self._check_same_model(other)
        return self._model._add_node({"op": "union", "a": self._node_id, "b": other._node_id})

    def difference(self, other: "SolidRef") -> "SolidRef":
        """Exact B-rep Boolean difference (`self - other`)."""
        self._check_same_model(other)
        return self._model._add_node({"op": "difference", "a": self._node_id, "b": other._node_id})

    def intersection(self, other: "SolidRef") -> "SolidRef":
        """Exact B-rep Boolean intersection (`self & other`)."""
        self._check_same_model(other)
        return self._model._add_node({"op": "intersection", "a": self._node_id, "b": other._node_id})

    def __or__(self, other: "SolidRef") -> "SolidRef":
        return self.union(other)

    def __sub__(self, other: "SolidRef") -> "SolidRef":
        return self.difference(other)

    def __and__(self, other: "SolidRef") -> "SolidRef":
        return self.intersection(other)

    def fillet(self, radius: ScalarLike) -> "SolidRef":
        """Rolling-ball fillet of radius `radius` applied to all edges of the solid."""
        return self._model._add_node(
            {"op": "fillet", "target": self._node_id, "radius": self._expr(radius)}
        )

    def chamfer(self, distance: ScalarLike) -> "SolidRef":
        """Equal-distance planar chamfer of size `distance` applied to all edges."""
        return self._model._add_node(
            {"op": "chamfer", "target": self._node_id, "distance": self._expr(distance)}
        )

    def shell(self, thickness: ScalarLike) -> "SolidRef":
        """Hollow the closed solid inward by `thickness` (fails closed if analytic offset degrades)."""
        return self._model._add_node(
            {"op": "shell", "target": self._node_id, "thickness": self._expr(thickness)}
        )

    def shell_open(
        self,
        thickness: ScalarLike,
        open_faces: Sequence[dict[str, Any]],
    ) -> "SolidRef":
        """Hollow the solid inward by `thickness` while removing the selected `open_faces`.

        Each entry in `open_faces` is a dict containing at least one of:
        - `"name"`: persistent face name (e.g. `"cube:top"`),
        - `"point"`: 3-vector on the face (may use `Expr`),
        - `"normal"`: 3-vector outward face normal (may use `Expr`).
        """
        if not open_faces:
            raise ValueError("shell_open requires at least one open_faces selector")
        encoded = []
        for idx, f in enumerate(open_faces):
            if not isinstance(f, dict):
                raise TypeError(f"open_faces[{idx}] must be a dict, got {type(f).__name__}")
            unknown = set(f.keys()) - _VALID_OPEN_FACE_KEYS
            if unknown:
                raise ValueError(
                    f"open_faces[{idx}] has unknown keys {sorted(unknown)}; "
                    f"valid keys are {sorted(_VALID_OPEN_FACE_KEYS)}"
                )
            entry: dict[str, Any] = {}
            if f.get("name") is not None:
                entry["name"] = str(f["name"])
            if f.get("point") is not None:
                entry["point"] = _vec3_dict(f["point"], owner=self._model)
            if f.get("normal") is not None:
                entry["normal"] = _vec3_dict(f["normal"], owner=self._model)
            if not entry:
                raise ValueError(
                    f"open_faces[{idx}] must specify at least one of 'name', 'point', or 'normal'"
                )
            encoded.append(entry)
        return self._model._add_node(
            {
                "op": "shell_open",
                "target": self._node_id,
                "thickness": self._expr(thickness),
                "open_faces": encoded,
            }
        )

    def translate(self, x: ScalarLike, y: ScalarLike, z: ScalarLike) -> "SolidRef":
        """Translate the solid by `(x, y, z)` in model units."""
        return self._model._add_node(
            {
                "op": "translate",
                "target": self._node_id,
                "x": self._expr(x),
                "y": self._expr(y),
                "z": self._expr(z),
            }
        )

    def rotate(self, x_deg: ScalarLike, y_deg: ScalarLike, z_deg: ScalarLike) -> "SolidRef":
        """Rotate the solid in **degrees** using `R = Rx(x_deg) @ Ry(y_deg) @ Rz(z_deg)` (Z first, then Y, then X).

        Note: `dcad.sim` URDF/MJCF `origin_rpy` uses opposite `Rz @ Ry @ Rx` order in radians.
        """
        return self._model._add_node(
            {
                "op": "rotate",
                "target": self._node_id,
                "x_deg": self._expr(x_deg),
                "y_deg": self._expr(y_deg),
                "z_deg": self._expr(z_deg),
            }
        )

    def scale(self, x: ScalarLike, y: ScalarLike, z: ScalarLike) -> "SolidRef":
        """Scale the solid by strictly positive `(x, y, z)`.

        Uniform scale works on all analytic solids; non-uniform scale is supported on
        planar solids only (curved quadrics fail closed).
        """
        return self._model._add_node(
            {
                "op": "scale",
                "target": self._node_id,
                "x": self._expr(x),
                "y": self._expr(y),
                "z": self._expr(z),
            }
        )

    def mirror(
        self,
        plane_origin: Sequence[ScalarLike],
        plane_normal: Sequence[ScalarLike],
    ) -> "SolidRef":
        """Reflect the solid across the plane `(plane_origin, plane_normal)` keeping outward normals."""
        return self._model._add_node(
            {
                "op": "mirror",
                "target": self._node_id,
                "plane_origin": _vec3_dict(plane_origin, owner=self._model),
                "plane_normal": _vec3_dict(plane_normal, owner=self._model),
            }
        )


class Model:
    """Parametric CAD model builder that traces Python calls into a native Rust B-rep DAG."""

    def __init__(self) -> None:
        self._params: list[ParamSpec] = []
        self._param_by_name: dict[str, int] = {}
        self._nodes: list[dict[str, Any]] = []

    def param(
        self,
        name: str,
        init: float,
        bounds: Optional[tuple[float, float]] = None,
    ) -> Expr:
        """Register a named scalar parameter and return its symbolic `Expr` handle."""
        if name in self._param_by_name:
            raise ValueError(f"Duplicate parameter name: {name!r}")
        if bounds is not None:
            lo, hi = float(bounds[0]), float(bounds[1])
            if lo > hi:
                raise ValueError(f"Parameter {name!r} bounds ({lo}, {hi}) have lower > upper")
            bounds = (lo, hi)
        idx = len(self._params)
        self._params.append(ParamSpec(name=name, index=idx, init=float(init), bounds=bounds))
        self._param_by_name[name] = idx
        return Expr({"op": "param", "index": idx}, owner=self)

    def _expr(self, val: ScalarLike) -> Expr:
        return as_expr(val, owner=self)

    def _add_node(self, node: dict[str, Any]) -> SolidRef:
        idx = len(self._nodes)
        self._nodes.append(node)
        return SolidRef(self, idx)

    def cube(
        self,
        sx: ScalarLike,
        sy: ScalarLike,
        sz: ScalarLike,
        *,
        centered: bool = False,
    ) -> SolidRef:
        """Axis-aligned box of size `(sx, sy, sz)`.

        Corner-aligned on `[0, sx] x [0, sy] x [0, sz]` by default; pass
        `centered=True` to center at `(0, 0, 0)`.
        """
        sx_e, sy_e, sz_e = self._expr(sx), self._expr(sy), self._expr(sz)
        ref = self._add_node(
            {"op": "cube", "sx": sx_e.to_dict(), "sy": sy_e.to_dict(), "sz": sz_e.to_dict()}
        )
        if centered:
            ref = ref.translate(-0.5 * sx_e, -0.5 * sy_e, -0.5 * sz_e)
        return ref

    box = cube

    def cylinder(
        self,
        radius: ScalarLike,
        height: ScalarLike,
        *,
        segments: int = 32,
        centered: bool = False,
    ) -> SolidRef:
        """Cylinder along `+Z` of `radius` and `height`.

        Centered in XY with base at `z = 0` (`z in [0, height]`) by default;
        pass `centered=True` to center Z on `[-height/2, +height/2]`.
        """
        r_e, h_e = self._expr(radius), self._expr(height)
        ref = self._add_node(
            {
                "op": "cylinder",
                "radius": r_e.to_dict(),
                "height": h_e.to_dict(),
                "segments": int(segments),
            }
        )
        if centered:
            ref = ref.translate(0.0, 0.0, -0.5 * h_e)
        return ref

    def sphere(self, radius: ScalarLike, *, segments: int = 32) -> SolidRef:
        """Sphere of `radius` centered at `(0, 0, 0)`."""
        return self._add_node(
            {"op": "sphere", "radius": self._expr(radius).to_dict(), "segments": int(segments)}
        )

    def cone(
        self,
        radius_bottom: ScalarLike,
        radius_top: ScalarLike,
        height: ScalarLike,
        *,
        segments: int = 32,
        centered: bool = False,
    ) -> SolidRef:
        """Cone or frustum along `+Z` with `radius_bottom` at `z = 0` and `radius_top` at `z = height`.

        Centered in XY; pass `centered=True` to center Z on `[-height/2, +height/2]`.
        """
        rb_e, rt_e, h_e = self._expr(radius_bottom), self._expr(radius_top), self._expr(height)
        ref = self._add_node(
            {
                "op": "cone",
                "radius_bottom": rb_e.to_dict(),
                "radius_top": rt_e.to_dict(),
                "height": h_e.to_dict(),
                "segments": int(segments),
            }
        )
        if centered:
            ref = ref.translate(0.0, 0.0, -0.5 * h_e)
        return ref

    def torus(
        self,
        major_radius: ScalarLike,
        minor_radius: ScalarLike,
        *,
        segments: int = 32,
    ) -> SolidRef:
        """Torus centered at `(0, 0, 0)` in the XY plane with ring axis `+Z`."""
        return self._add_node(
            {
                "op": "torus",
                "major_radius": self._expr(major_radius).to_dict(),
                "minor_radius": self._expr(minor_radius).to_dict(),
                "segments": int(segments),
            }
        )

    def wedge(
        self,
        sx: ScalarLike,
        sy: ScalarLike,
        sz: ScalarLike,
        *,
        centered: bool = False,
    ) -> SolidRef:
        """Right-triangular prism: right triangle in XZ (`[0, sx] x [0, sz]`, hypotenuse `(sx,0)-(0,sz)`) extruded along `+Y` (`[0, sy]`).

        Pass `centered=True` to center its bounding box at `(0, 0, 0)`.
        """
        sx_e, sy_e, sz_e = self._expr(sx), self._expr(sy), self._expr(sz)
        ref = self._add_node(
            {"op": "wedge", "sx": sx_e.to_dict(), "sy": sy_e.to_dict(), "sz": sz_e.to_dict()}
        )
        if centered:
            ref = ref.translate(-0.5 * sx_e, -0.5 * sy_e, -0.5 * sz_e)
        return ref

    def prism(
        self,
        sides: int,
        radius: ScalarLike,
        height: ScalarLike,
        *,
        centered: bool = False,
    ) -> SolidRef:
        """Regular `sides`-sided prism of circumradius `radius` along `+Z` (`z in [0, height]`).

        Centered in XY; pass `centered=True` to center Z on `[-height/2, +height/2]`.
        """
        r_e, h_e = self._expr(radius), self._expr(height)
        ref = self._add_node(
            {
                "op": "prism",
                "sides": int(sides),
                "radius": r_e.to_dict(),
                "height": h_e.to_dict(),
            }
        )
        if centered:
            ref = ref.translate(0.0, 0.0, -0.5 * h_e)
        return ref

    def extrude(
        self,
        points: Sequence[Sequence[ScalarLike]],
        direction: Sequence[ScalarLike],
        *,
        origin: Sequence[ScalarLike] = (0.0, 0.0, 0.0),
        x_dir: Sequence[ScalarLike] = (1.0, 0.0, 0.0),
        y_dir: Sequence[ScalarLike] = (0.0, 1.0, 0.0),
    ) -> SolidRef:
        """Extrude a closed 2D polygon `points` on `(origin, x_dir, y_dir)` along 3-vector `direction`."""
        return self._add_node(
            {
                "op": "extrude",
                "profile": _profile_dict(
                    points, owner=self, origin=origin, x_dir=x_dir, y_dir=y_dir
                ),
                "direction": _vec3_dict(direction, owner=self),
            }
        )

    def revolve(
        self,
        points: Sequence[Sequence[ScalarLike]],
        *,
        axis_origin: Sequence[ScalarLike] = (0.0, 0.0, 0.0),
        axis_dir: Sequence[ScalarLike] = (0.0, 0.0, 1.0),
        angle_deg: ScalarLike = 360.0,
        origin: Sequence[ScalarLike] = (0.0, 0.0, 0.0),
        x_dir: Sequence[ScalarLike] = (1.0, 0.0, 0.0),
        y_dir: Sequence[ScalarLike] = (0.0, 0.0, 1.0),
    ) -> SolidRef:
        """Revolve a closed 2D line profile around `axis_dir` by `angle_deg` (default: XZ profile around `+Z`)."""
        return self._add_node(
            {
                "op": "revolve",
                "profile": _profile_dict(
                    points, owner=self, origin=origin, x_dir=x_dir, y_dir=y_dir
                ),
                "axis_origin": _vec3_dict(axis_origin, owner=self),
                "axis_dir": _vec3_dict(axis_dir, owner=self),
                "angle_deg": self._expr(angle_deg).to_dict(),
            }
        )

    def loft(
        self,
        profiles: Sequence[dict[str, Any]],
        *,
        closed: bool = False,
    ) -> SolidRef:
        """Ruled loft across a sequence of `{"points": [...], "origin": ..., "x_dir": ..., "y_dir": ...}` profiles."""
        encoded = [
            _profile_dict(
                p["points"],
                owner=self,
                origin=p.get("origin", (0.0, 0.0, 0.0)),
                x_dir=p.get("x_dir", (1.0, 0.0, 0.0)),
                y_dir=p.get("y_dir", (0.0, 1.0, 0.0)),
            )
            for p in profiles
        ]
        return self._add_node({"op": "loft", "profiles": encoded, "closed": bool(closed)})

    def sweep_circle(
        self,
        profile_radius: ScalarLike,
        path_radius: ScalarLike,
        *,
        path_center: Sequence[ScalarLike] = (0.0, 0.0, 0.0),
        path_normal: Sequence[ScalarLike] = (0.0, 0.0, 1.0),
        profile_segments: int = 12,
        path_segments: int = 32,
    ) -> SolidRef:
        """Sweep a polygonal circular profile along a 3D circular path."""
        return self._add_node(
            {
                "op": "sweep_circle",
                "profile_radius": self._expr(profile_radius).to_dict(),
                "profile_segments": int(profile_segments),
                "path_center": _vec3_dict(path_center, owner=self),
                "path_radius": self._expr(path_radius).to_dict(),
                "path_normal": _vec3_dict(path_normal, owner=self),
                "path_segments": int(path_segments),
            }
        )

    def sweep_helix(
        self,
        profile_radius: ScalarLike,
        helix_radius: ScalarLike,
        pitch: ScalarLike,
        height: ScalarLike,
        turns: ScalarLike,
        *,
        profile_segments: int = 10,
        path_segments: int = 32,
    ) -> SolidRef:
        """Sweep a circular profile along a helix (note: emits Bilinear surfaces; requires Bilinear diff support)."""
        return self._add_node(
            {
                "op": "sweep_helix",
                "profile_radius": self._expr(profile_radius).to_dict(),
                "profile_segments": int(profile_segments),
                "helix_radius": self._expr(helix_radius).to_dict(),
                "pitch": self._expr(pitch).to_dict(),
                "height": self._expr(height).to_dict(),
                "turns": self._expr(turns).to_dict(),
                "path_segments": int(path_segments),
            }
        )

    def compile(self, output: SolidRef) -> "CompiledProgram":
        """Compile a single output `SolidRef` into a differentiable `CompiledProgram`."""
        if output._model is not self:
            raise ValueError("Output SolidRef must belong to this Model")
        spec = {
            "num_params": len(self._params),
            "param_names": [p.name for p in self._params],
            "nodes": self._nodes,
            "output": output.node_id,
        }
        spec_json = json.dumps(spec)
        rust_prog = _dcad.Program.from_json(spec_json)
        return CompiledProgram(rust_prog, list(self._params), spec_json)

    def compile_many(self, outputs: dict[str, SolidRef]) -> dict[str, "CompiledProgram"]:
        """Compile multiple named parts sharing ONE parameter vector `theta`.

        Because dead DAG nodes are skipped per output in Rust, each compiled part
        evaluates only its own ancestors while sharing identical parameter indices
        (ideal for multi-link articulated assemblies).
        """
        return {name: self.compile(ref) for name, ref in outputs.items()}


class CompiledProgram:
    """Compiled differentiable CAD program callable inside PyTorch autograd graphs."""

    def __init__(
        self,
        rust_program: _dcad.Program,
        params: list[ParamSpec],
        spec_json: str,
    ) -> None:
        self._rust = rust_program
        self._params = params
        self._spec_json = spec_json

    @property
    def num_params(self) -> int:
        return len(self._params)

    @property
    def param_names(self) -> list[str]:
        return [p.name for p in self._params]

    @property
    def bounds(self) -> list[Optional[tuple[float, float]]]:
        return [p.bounds for p in self._params]

    @property
    def spec_json(self) -> str:
        return self._spec_json

    @property
    def rust_program(self) -> _dcad.Program:
        return self._rust

    def initial_theta(
        self,
        *,
        device: str | torch.device = "cpu",
        dtype: torch.dtype = torch.float64,
        requires_grad: bool = True,
    ) -> torch.Tensor:
        """Return initial parameter tensor (defaults to `float64`; pass `mesh_dtype=torch.float32` in `forward` for `nvdiffrast`)."""
        return torch.tensor(
            [p.init for p in self._params],
            device=device,
            dtype=dtype,
            requires_grad=requires_grad,
        )

    def params_dict(self, theta: torch.Tensor | Sequence[float]) -> dict[str, float]:
        vals = theta.detach().cpu().tolist() if isinstance(theta, torch.Tensor) else list(theta)
        return {p.name: float(v) for p, v in zip(self._params, vals)}

    def forward(
        self,
        theta: torch.Tensor,
        *,
        circle_segments: int = 24,
        height_segments: int = 2,
        probe_h: float = 1e-6,
        expected_signature: Optional[_dcad.TopologySignature] = None,
        mesh_dtype: Optional[torch.dtype] = None,
        retain_handle: bool = False,
        pre_captured: Optional[_dcad.CaptureHandle] = None,
    ) -> tuple[torch.Tensor, torch.Tensor, CaptureMeta]:
        """Evaluate B-rep mesh `(verts, faces)` connected to `theta` via PyTorch autograd."""
        meta = CaptureMeta()
        retain_for_grad = bool(torch.is_grad_enabled() and theta.requires_grad)
        verts, faces = BRepDiffFunction.apply(
            theta,
            self._rust,
            int(circle_segments),
            int(height_segments),
            float(probe_h),
            expected_signature,
            meta,
            mesh_dtype,
            bool(retain_handle),
            pre_captured,
            retain_for_grad,
        )
        return verts, faces, meta

    def forward_with_normals(
        self,
        theta: torch.Tensor,
        *,
        circle_segments: int = 24,
        height_segments: int = 2,
        probe_h: float = 1e-6,
        expected_signature: Optional[_dcad.TopologySignature] = None,
        mesh_dtype: Optional[torch.dtype] = None,
        retain_handle: bool = False,
        pre_captured: Optional[_dcad.CaptureHandle] = None,
    ) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor, CaptureMeta]:
        """Evaluate watertight `(verts, faces)` PLUS differentiable split-corner
        analytical `(normals, attr_faces, face_ids)` for RGB/shading `nvdiffrast`.
        """
        meta = CaptureMeta()
        retain_for_grad = bool(torch.is_grad_enabled() and theta.requires_grad)
        verts, faces, normals, attr_faces, face_ids = BRepDiffNormalsFunction.apply(
            theta,
            self._rust,
            int(circle_segments),
            int(height_segments),
            float(probe_h),
            expected_signature,
            meta,
            mesh_dtype,
            bool(retain_handle),
            pre_captured,
            retain_for_grad,
        )
        return verts, faces, normals, attr_faces, face_ids, meta

    def __call__(
        self,
        theta: torch.Tensor,
        *,
        circle_segments: int = 24,
        height_segments: int = 2,
        probe_h: float = 1e-6,
        expected_signature: Optional[_dcad.TopologySignature] = None,
        mesh_dtype: Optional[torch.dtype] = None,
        retain_handle: bool = False,
        pre_captured: Optional[_dcad.CaptureHandle] = None,
    ) -> tuple[torch.Tensor, torch.Tensor, CaptureMeta]:
        return self.forward(
            theta,
            circle_segments=circle_segments,
            height_segments=height_segments,
            probe_h=probe_h,
            expected_signature=expected_signature,
            mesh_dtype=mesh_dtype,
            retain_handle=retain_handle,
            pre_captured=pre_captured,
        )

    def capture(
        self,
        theta: torch.Tensor | Sequence[float],
        *,
        circle_segments: int = 24,
        height_segments: int = 2,
        expected_signature: Optional[_dcad.TopologySignature] = None,
        retain_for_grad: bool = True,
    ) -> _dcad.CaptureHandle:
        """Build the B-rep at `theta` and capture a frozen tessellation handle directly."""
        vals = theta.detach().cpu().tolist() if isinstance(theta, torch.Tensor) else [float(x) for x in theta]
        return self._rust.capture(
            vals,
            int(circle_segments),
            int(height_segments),
            expected_signature,
            bool(retain_for_grad),
        )

    def export_step(
        self,
        theta: torch.Tensor | Sequence[float],
        path: str | Path,
    ) -> Path:
        """Write exact ISO 10303-21 STEP B-rep at `theta` without paying for tessellation."""
        vals = theta.detach().cpu().tolist() if isinstance(theta, torch.Tensor) else [float(x) for x in theta]
        out = Path(path)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_bytes(self._rust.export_step_bytes(vals))
        return out

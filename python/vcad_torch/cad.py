"""Pythonic parametric CAD builder API compiling to vcad-kernel-diff programs."""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Optional, Sequence

import torch

from . import _vcad_torch
from .autograd import BRepDiffFunction, CaptureMeta
from .expr import Expr, ScalarLike, as_expr


def _vec3_dict(v: Sequence[ScalarLike]) -> list[dict[str, Any]]:
    if len(v) != 3:
        raise ValueError(f"Expected 3-vector, got length {len(v)}")
    return [as_expr(v[0]).to_dict(), as_expr(v[1]).to_dict(), as_expr(v[2]).to_dict()]


def _profile_dict(
    points: Sequence[Sequence[ScalarLike]],
    origin: Sequence[ScalarLike] = (0.0, 0.0, 0.0),
    x_dir: Sequence[ScalarLike] = (1.0, 0.0, 0.0),
    y_dir: Sequence[ScalarLike] = (0.0, 1.0, 0.0),
) -> dict[str, Any]:
    if len(points) < 3:
        raise ValueError("Sketch profile requires at least 3 2D points")
    return {
        "origin": _vec3_dict(origin),
        "x_dir": _vec3_dict(x_dir),
        "y_dir": _vec3_dict(y_dir),
        "points": [[as_expr(p[0]).to_dict(), as_expr(p[1]).to_dict()] for p in points],
    }


@dataclass(frozen=True)
class ParamSpec:
    name: str
    index: int
    init: float
    bounds: Optional[tuple[float, float]] = None


class SolidRef:
    """Handle to a CAD solid node inside a `Model` DAG."""

    def __init__(self, model: "Model", node_id: int) -> None:
        self._model = model
        self._node_id = node_id

    @property
    def node_id(self) -> int:
        return self._node_id

    def _check_same_model(self, other: "SolidRef") -> None:
        if not isinstance(other, SolidRef) or other._model is not self._model:
            raise ValueError("Boolean operands must belong to the same vcad_torch.Model")

    def union(self, other: "SolidRef") -> "SolidRef":
        self._check_same_model(other)
        return self._model._add_node({"op": "union", "a": self._node_id, "b": other._node_id})

    def difference(self, other: "SolidRef") -> "SolidRef":
        self._check_same_model(other)
        return self._model._add_node({"op": "difference", "a": self._node_id, "b": other._node_id})

    def intersection(self, other: "SolidRef") -> "SolidRef":
        self._check_same_model(other)
        return self._model._add_node({"op": "intersection", "a": self._node_id, "b": other._node_id})

    def __or__(self, other: "SolidRef") -> "SolidRef":
        return self.union(other)

    def __sub__(self, other: "SolidRef") -> "SolidRef":
        return self.difference(other)

    def __and__(self, other: "SolidRef") -> "SolidRef":
        return self.intersection(other)

    def fillet(self, radius: ScalarLike) -> "SolidRef":
        return self._model._add_node(
            {"op": "fillet", "target": self._node_id, "radius": as_expr(radius).to_dict()}
        )

    def chamfer(self, distance: ScalarLike) -> "SolidRef":
        return self._model._add_node(
            {"op": "chamfer", "target": self._node_id, "distance": as_expr(distance).to_dict()}
        )

    def shell(self, thickness: ScalarLike) -> "SolidRef":
        return self._model._add_node(
            {"op": "shell", "target": self._node_id, "thickness": as_expr(thickness).to_dict()}
        )

    def shell_open(
        self,
        thickness: ScalarLike,
        open_faces: Sequence[dict[str, Any]],
    ) -> "SolidRef":
        encoded = []
        for f in open_faces:
            entry: dict[str, Any] = {}
            if f.get("name") is not None:
                entry["name"] = str(f["name"])
            if f.get("point") is not None:
                entry["point"] = _vec3_dict(f["point"])
            if f.get("normal") is not None:
                entry["normal"] = _vec3_dict(f["normal"])
            encoded.append(entry)
        return self._model._add_node(
            {
                "op": "shell_open",
                "target": self._node_id,
                "thickness": as_expr(thickness).to_dict(),
                "open_faces": encoded,
            }
        )

    def translate(self, x: ScalarLike, y: ScalarLike, z: ScalarLike) -> "SolidRef":
        return self._model._add_node(
            {
                "op": "translate",
                "target": self._node_id,
                "x": as_expr(x).to_dict(),
                "y": as_expr(y).to_dict(),
                "z": as_expr(z).to_dict(),
            }
        )

    def rotate(self, x_deg: ScalarLike, y_deg: ScalarLike, z_deg: ScalarLike) -> "SolidRef":
        return self._model._add_node(
            {
                "op": "rotate",
                "target": self._node_id,
                "x_deg": as_expr(x_deg).to_dict(),
                "y_deg": as_expr(y_deg).to_dict(),
                "z_deg": as_expr(z_deg).to_dict(),
            }
        )

    def scale(self, x: ScalarLike, y: ScalarLike, z: ScalarLike) -> "SolidRef":
        return self._model._add_node(
            {
                "op": "scale",
                "target": self._node_id,
                "x": as_expr(x).to_dict(),
                "y": as_expr(y).to_dict(),
                "z": as_expr(z).to_dict(),
            }
        )

    def mirror(
        self,
        plane_origin: Sequence[ScalarLike],
        plane_normal: Sequence[ScalarLike],
    ) -> "SolidRef":
        return self._model._add_node(
            {
                "op": "mirror",
                "target": self._node_id,
                "plane_origin": _vec3_dict(plane_origin),
                "plane_normal": _vec3_dict(plane_normal),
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
        if name in self._param_by_name:
            raise ValueError(f"Duplicate parameter name: {name!r}")
        idx = len(self._params)
        self._params.append(ParamSpec(name=name, index=idx, init=float(init), bounds=bounds))
        self._param_by_name[name] = idx
        return Expr({"op": "param", "index": idx})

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
        sx_e, sy_e, sz_e = as_expr(sx), as_expr(sy), as_expr(sz)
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
        r_e, h_e = as_expr(radius), as_expr(height)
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
        return self._add_node(
            {"op": "sphere", "radius": as_expr(radius).to_dict(), "segments": int(segments)}
        )

    def cone(
        self,
        radius_bottom: ScalarLike,
        radius_top: ScalarLike,
        height: ScalarLike,
        *,
        segments: int = 32,
    ) -> SolidRef:
        return self._add_node(
            {
                "op": "cone",
                "radius_bottom": as_expr(radius_bottom).to_dict(),
                "radius_top": as_expr(radius_top).to_dict(),
                "height": as_expr(height).to_dict(),
                "segments": int(segments),
            }
        )

    def torus(
        self,
        major_radius: ScalarLike,
        minor_radius: ScalarLike,
        *,
        segments: int = 32,
    ) -> SolidRef:
        return self._add_node(
            {
                "op": "torus",
                "major_radius": as_expr(major_radius).to_dict(),
                "minor_radius": as_expr(minor_radius).to_dict(),
                "segments": int(segments),
            }
        )

    def wedge(self, sx: ScalarLike, sy: ScalarLike, sz: ScalarLike) -> SolidRef:
        return self._add_node(
            {
                "op": "wedge",
                "sx": as_expr(sx).to_dict(),
                "sy": as_expr(sy).to_dict(),
                "sz": as_expr(sz).to_dict(),
            }
        )

    def prism(self, sides: int, radius: ScalarLike, height: ScalarLike) -> SolidRef:
        return self._add_node(
            {
                "op": "prism",
                "sides": int(sides),
                "radius": as_expr(radius).to_dict(),
                "height": as_expr(height).to_dict(),
            }
        )

    def extrude(
        self,
        points: Sequence[Sequence[ScalarLike]],
        direction: Sequence[ScalarLike],
        *,
        origin: Sequence[ScalarLike] = (0.0, 0.0, 0.0),
        x_dir: Sequence[ScalarLike] = (1.0, 0.0, 0.0),
        y_dir: Sequence[ScalarLike] = (0.0, 1.0, 0.0),
    ) -> SolidRef:
        return self._add_node(
            {
                "op": "extrude",
                "profile": _profile_dict(points, origin=origin, x_dir=x_dir, y_dir=y_dir),
                "direction": _vec3_dict(direction),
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
        """Revolve a closed 2D line profile around `axis_dir` (default: XZ profile around +Z)."""
        return self._add_node(
            {
                "op": "revolve",
                "profile": _profile_dict(points, origin=origin, x_dir=x_dir, y_dir=y_dir),
                "axis_origin": _vec3_dict(axis_origin),
                "axis_dir": _vec3_dict(axis_dir),
                "angle_deg": as_expr(angle_deg).to_dict(),
            }
        )

    def loft(
        self,
        profiles: Sequence[dict[str, Any]],
        *,
        closed: bool = False,
    ) -> SolidRef:
        encoded = [
            _profile_dict(
                p["points"],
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
        return self._add_node(
            {
                "op": "sweep_circle",
                "profile_radius": as_expr(profile_radius).to_dict(),
                "profile_segments": int(profile_segments),
                "path_center": _vec3_dict(path_center),
                "path_radius": as_expr(path_radius).to_dict(),
                "path_normal": _vec3_dict(path_normal),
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
        return self._add_node(
            {
                "op": "sweep_helix",
                "profile_radius": as_expr(profile_radius).to_dict(),
                "profile_segments": int(profile_segments),
                "helix_radius": as_expr(helix_radius).to_dict(),
                "pitch": as_expr(pitch).to_dict(),
                "height": as_expr(height).to_dict(),
                "turns": as_expr(turns).to_dict(),
                "path_segments": int(path_segments),
            }
        )

    def compile(self, output: SolidRef) -> "CompiledProgram":
        if output._model is not self:
            raise ValueError("Output SolidRef must belong to this Model")
        spec = {
            "num_params": len(self._params),
            "param_names": [p.name for p in self._params],
            "nodes": self._nodes,
            "output": output.node_id,
        }
        spec_json = json.dumps(spec)
        rust_prog = _vcad_torch.Program.from_json(spec_json)
        return CompiledProgram(rust_prog, list(self._params), spec_json)


class CompiledProgram:
    """Compiled differentiable CAD program callable inside PyTorch autograd graphs."""

    def __init__(
        self,
        rust_program: _vcad_torch.Program,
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
    def rust_program(self) -> _vcad_torch.Program:
        return self._rust

    def initial_theta(
        self,
        *,
        device: str | torch.device = "cpu",
        dtype: torch.dtype = torch.float32,
        requires_grad: bool = True,
    ) -> torch.Tensor:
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
        expected_signature: Optional[_vcad_torch.TopologySignature] = None,
    ) -> tuple[torch.Tensor, torch.Tensor, CaptureMeta]:
        """Evaluate B-rep mesh `(verts, faces)` connected to `theta` via PyTorch autograd."""
        meta = CaptureMeta()
        verts, faces = BRepDiffFunction.apply(
            theta,
            self._rust,
            int(circle_segments),
            int(height_segments),
            float(probe_h),
            expected_signature,
            meta,
        )
        return verts, faces, meta

    def __call__(
        self,
        theta: torch.Tensor,
        *,
        circle_segments: int = 24,
        height_segments: int = 2,
        probe_h: float = 1e-6,
        expected_signature: Optional[_vcad_torch.TopologySignature] = None,
    ) -> tuple[torch.Tensor, torch.Tensor, CaptureMeta]:
        return self.forward(
            theta,
            circle_segments=circle_segments,
            height_segments=height_segments,
            probe_h=probe_h,
            expected_signature=expected_signature,
        )

    def capture(
        self,
        theta: torch.Tensor | Sequence[float],
        *,
        circle_segments: int = 24,
        height_segments: int = 2,
        expected_signature: Optional[_vcad_torch.TopologySignature] = None,
    ) -> _vcad_torch.CaptureHandle:
        vals = theta.detach().cpu().tolist() if isinstance(theta, torch.Tensor) else [float(x) for x in theta]
        return self._rust.capture(vals, int(circle_segments), int(height_segments), expected_signature)

    def export_step(
        self,
        theta: torch.Tensor | Sequence[float],
        path: str | Path,
        *,
        circle_segments: int = 32,
        height_segments: int = 2,
    ) -> Path:
        cap = self.capture(theta, circle_segments=circle_segments, height_segments=height_segments)
        out = Path(path)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_bytes(cap.export_step_bytes())
        return out

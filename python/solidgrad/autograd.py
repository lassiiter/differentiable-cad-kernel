"""PyTorch autograd.Function bridge to the reverse pass of a capture."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Optional

import numpy as np
import torch
from torch.autograd.function import once_differentiable

from . import _solidgrad
from .mesh_frame import MeshFrame


def _mesh_positions(
    cap: _solidgrad.CaptureHandle, dtype: torch.dtype, faces: bytes, frame: MeshFrame | None,
) -> torch.Tensor:
    # Validate before transferring to the output device. Keep the double
    # capture for derivatives, STEP and a caller's higher precision retry.
    if frame is not None:
        return frame._positions(cap.vertices_f64_bytes(), faces, dtype)
    if dtype == torch.float32:
        data = np.frombuffer(cap.vertices_f32_bytes(), dtype="<f4")
    else:
        data = np.frombuffer(cap.vertices_f64_bytes(), dtype="<f8")
    return torch.from_numpy(data.reshape(-1, 3).copy())


def _world_gradient(grad: torch.Tensor, frame: MeshFrame | None) -> bytes:
    # For row vectors the transpose pullback of world @ axes.T is local @ axes.
    values = grad.detach().to(device="cpu", dtype=torch.float64)
    if frame is not None:
        values = frame.vectors_to_world(values)
    return np.ascontiguousarray(values.numpy(), dtype="<f8").tobytes()


@dataclass
class CaptureMeta:
    """Diagnostics and topology metadata returned from a frozen-topology forward pass."""

    signature: Any = None
    census: dict[str, int] = field(default_factory=dict)
    all_analytic: bool = True
    build_ms: float = 0.0
    capture_ms: float = 0.0
    volume: float = 0.0
    backward_timing_ms: dict[str, float] = field(default_factory=dict)
    handle: Any = None
    mesh_frame: MeshFrame | None = None

    def __post_init__(self) -> None:
        if self.mesh_frame is not None and not isinstance(self.mesh_frame, MeshFrame):
            raise TypeError("mesh_frame must be a MeshFrame")


def _capture_for_forward(
    theta: torch.Tensor,
    rust_program: _solidgrad.Program,
    circle_segments: int,
    height_segments: int,
    expected_signature: Optional[_solidgrad.TopologySignature],
    pre_captured: Optional[_solidgrad.CaptureHandle],
    retain_for_grad: bool,
) -> _solidgrad.CaptureHandle:
    theta_list = theta.detach().to(device="cpu", dtype=torch.float64).tolist()
    # Callers sample grad mode outside Function.apply.
    keep_solids = bool(retain_for_grad and theta.requires_grad)
    if pre_captured is not None:
        pre_captured.validate_reuse(
            rust_program, theta_list, circle_segments, height_segments, keep_solids, expected_signature,
        )
        return pre_captured
    return rust_program.capture(
        theta_list, circle_segments, height_segments, expected_signature, keep_solids,
    )


class _PlateIntegral(torch.autograd.Function):
    """Cache the checked rates for one continuous observation on first use."""

    @staticmethod
    def forward(ctx, theta, values, jacobian):
        ctx.jacobian = jacobian
        ctx.save_for_backward(theta)
        ctx.rates = None
        return theta.new_tensor(values())

    @staticmethod
    @once_differentiable
    def backward(ctx, grad):
        (theta,) = ctx.saved_tensors
        if ctx.rates is None:
            ctx.rates = theta.new_tensor(ctx.jacobian()).reshape(theta.numel(), grad.numel())
        return (ctx.rates * grad).sum(dim=1), None, None


class _PlateInertia(torch.autograd.Function):
    """Inertia, contracted with the incoming gradient in one pass."""

    @staticmethod
    def forward(ctx, theta, handle):
        ctx.handle = handle
        ctx.save_for_backward(theta)
        return theta.new_tensor(handle.plate_inertia())

    @staticmethod
    @once_differentiable
    def backward(ctx, grad):
        (theta,) = ctx.saved_tensors
        return theta.new_tensor(ctx.handle.plate_inertia_pullback(grad.tolist())), None


class _Integrals(torch.autograd.Function):
    """All integrals, with rates only for those that a loss uses."""

    @staticmethod
    def forward(ctx, theta, handle):
        ctx.handle = handle
        ctx.save_for_backward(theta)
        return theta.new_tensor(handle.integrals())

    @staticmethod
    @once_differentiable
    def backward(ctx, grad):
        (theta,) = ctx.saved_tensors
        used = grad.nonzero().flatten().tolist()
        if not used:
            return torch.zeros_like(theta), None
        rates = theta.new_tensor(ctx.handle.integral_jacobian(used))
        return rates.reshape(theta.numel(), len(used)) @ grad[used].to(theta), None


class _Measured(torch.autograd.Function):
    """Distances with their rates, one row of each per value."""

    @staticmethod
    def forward(ctx, theta, values, rates, names):
        ctx.rates, ctx.names = rates, names
        ctx.save_for_backward(theta)
        return theta.new_tensor(values)

    @staticmethod
    @once_differentiable
    def backward(ctx, grad):
        (theta,) = ctx.saved_tensors
        out = torch.zeros_like(theta)
        # Rates are missed only for values that the loss uses.
        for i in grad.nonzero().flatten().tolist():
            for k, rate in enumerate(ctx.rates[i]):
                if rate is None:
                    raise _solidgrad.DiffError(
                        f"parameter {ctx.names[k]} has no single rate for this distance, because "
                        "parts touch, faces line up or several places are equally close"
                    )
            out += grad[i] * theta.new_tensor(ctx.rates[i])
        return out, None, None, None


class _AtPoints(torch.autograd.Function):
    """Adds nothing to distances but their rates as the points move."""

    @staticmethod
    def forward(ctx, points, ways):
        ctx.ways = ways
        ctx.save_for_backward(points)
        return points.new_zeros(len(ways))

    @staticmethod
    @once_differentiable
    def backward(ctx, grad):
        (points,) = ctx.saved_tensors
        used = set(grad.nonzero().flatten().tolist())
        if any(ctx.ways[i] is None for i in used):
            raise _solidgrad.DiffError(
                "a point on the surface or equally close to several places has no single rate"
            )
        ways = [w if i in used else (0.0, 0.0, 0.0) for i, w in enumerate(ctx.ways)]
        return points.new_tensor(ways).reshape(-1, 3) * grad[:, None], None


class BRepDiffFunction(torch.autograd.Function):
    """Differentiable CAD op backed by the geometry core.

    Forward builds the solid at `theta` (or reuses a `CaptureHandle`) and
    returns `(verts, faces)` on `theta.device` in `mesh_dtype`, which defaults
    to `theta.dtype`. Pass `torch.float32` to keep `theta` in `float64` while
    feeding `float32` vertices to `nvdiffrast`.

    Backward is `@once_differentiable`. It turns per-vertex gradients `dL/dV`
    into the exact `dL/dtheta` of the mesh in one reverse pass.
    """

    @staticmethod
    def forward(  # type: ignore[override]
        ctx: Any,
        theta: torch.Tensor,
        rust_program: _solidgrad.Program,
        circle_segments: int,
        height_segments: int,
        expected_signature: Optional[_solidgrad.TopologySignature],
        meta: CaptureMeta,
        mesh_dtype: Optional[torch.dtype] = None,
        retain_handle: bool = False,
        pre_captured: Optional[_solidgrad.CaptureHandle] = None,
        retain_for_grad: bool = True,
    ) -> tuple[torch.Tensor, torch.Tensor]:
        if theta.ndim != 1:
            raise ValueError(f"Expected 1-D theta tensor, got shape {tuple(theta.shape)}")
        out_dtype = mesh_dtype if mesh_dtype is not None else theta.dtype
        if out_dtype not in (torch.float32, torch.float64):
            raise TypeError(
                f"BRepDiffFunction outputs float32 or float64 vertices, got {out_dtype}"
            )

        cap = _capture_for_forward(
            theta, rust_program, int(circle_segments), int(height_segments),
            expected_signature, pre_captured, retain_for_grad,
        )

        triangles = cap.triangles_u32_bytes()
        # Keep the actual frame for backward, independent of edits to metadata.
        ctx.mesh_frame = meta.mesh_frame
        positions = _mesh_positions(cap, out_dtype, triangles, ctx.mesh_frame)
        faces_np = np.frombuffer(triangles, dtype=np.uint32).reshape(-1, 3).astype(np.int32)

        verts = positions.to(device=theta.device)
        faces = torch.from_numpy(faces_np).to(device=theta.device, dtype=torch.int32)

        census_tuple = cap.surface_census()
        meta.signature = cap.signature
        meta.census = {
            "plane": census_tuple[0],
            "cylinder": census_tuple[1],
            "sphere": census_tuple[2],
            "cone": census_tuple[3],
            "torus": census_tuple[4],
            "bilinear": census_tuple[5],
            "bspline": census_tuple[6],
        }
        meta.all_analytic = cap.all_analytic()
        meta.build_ms = cap.build_ms
        meta.capture_ms = cap.capture_ms
        meta.volume = cap.volume
        meta.handle = cap if retain_handle else None

        ctx.cap = cap
        ctx.theta_device = theta.device
        ctx.theta_dtype = theta.dtype
        ctx.meta = meta
        ctx.mark_non_differentiable(faces)

        return verts, faces

    @staticmethod
    @once_differentiable
    def backward(  # type: ignore[override]
        ctx: Any,
        grad_verts: Optional[torch.Tensor],
        grad_faces: Optional[torch.Tensor],
    ) -> tuple[Optional[torch.Tensor], None, None, None, None, None, None, None, None, None]:
        if grad_verts is None:
            return None, None, None, None, None, None, None, None, None, None

        grad = _world_gradient(grad_verts, ctx.mesh_frame)
        grad_theta_list, timing = ctx.cap.backward_bytes(grad)
        ctx.meta.backward_timing_ms = {
            "pullback_ms": timing[0],
            "synthesis_ms": timing[1],
            "contract_ms": timing[2],
            "total_ms": timing[3],
        }
        grad_theta = torch.tensor(
            grad_theta_list,
            device=ctx.theta_device,
            dtype=ctx.theta_dtype,
        )
        return grad_theta, None, None, None, None, None, None, None, None, None


class BRepDiffNormalsFunction(torch.autograd.Function):
    """Differentiable B-rep op returning watertight `(verts, faces)` PLUS
    split-corner analytical `(normals, attr_faces, face_ids)` for RGB/shading
    `nvdiffrast` rendering (`dr.rasterize` + `dr.interpolate`).

    Both `verts` (`(N, 3)`) and `normals` (`(C, 3)`) carry exact gradients back
    to `theta` in one reverse pass.
    """

    @staticmethod
    def forward(  # type: ignore[override]
        ctx: Any,
        theta: torch.Tensor,
        rust_program: _solidgrad.Program,
        circle_segments: int,
        height_segments: int,
        expected_signature: Optional[_solidgrad.TopologySignature],
        meta: CaptureMeta,
        mesh_dtype: Optional[torch.dtype] = None,
        retain_handle: bool = False,
        pre_captured: Optional[_solidgrad.CaptureHandle] = None,
        retain_for_grad: bool = True,
    ) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
        if theta.ndim != 1:
            raise ValueError(f"Expected 1-D theta tensor, got shape {tuple(theta.shape)}")
        out_dtype = mesh_dtype if mesh_dtype is not None else theta.dtype
        if out_dtype not in (torch.float32, torch.float64):
            raise TypeError(
                f"BRepDiffNormalsFunction outputs float32 or float64 tensors, got {out_dtype}"
            )

        cap = _capture_for_forward(
            theta, rust_program, int(circle_segments), int(height_segments),
            expected_signature, pre_captured, retain_for_grad,
        )

        triangles = cap.triangles_u32_bytes()
        # Keep the actual frame for backward, independent of edits to metadata.
        ctx.mesh_frame = meta.mesh_frame
        positions = _mesh_positions(cap, out_dtype, triangles, ctx.mesh_frame)
        faces_np = np.frombuffer(triangles, dtype=np.uint32).reshape(-1, 3).astype(np.int32)
        normals_np = np.frombuffer(cap.corner_normals_f64_bytes(), dtype=np.float64).reshape(-1, 3).copy()
        normals = torch.from_numpy(normals_np)
        if ctx.mesh_frame is not None:
            normals = ctx.mesh_frame.vectors_to_local(normals)
        attr_faces_np = np.frombuffer(cap.attr_triangles_u32_bytes(), dtype=np.uint32).reshape(-1, 3).astype(np.int32)
        face_ids_np = np.frombuffer(cap.triangle_faces_u32_bytes(), dtype=np.uint32).astype(np.int32)

        verts = positions.to(device=theta.device)
        faces = torch.from_numpy(faces_np).to(device=theta.device, dtype=torch.int32)
        normals = normals.to(device=theta.device, dtype=out_dtype)
        attr_faces = torch.from_numpy(attr_faces_np).to(device=theta.device, dtype=torch.int32)
        face_ids = torch.from_numpy(face_ids_np).to(device=theta.device, dtype=torch.int32)

        census_tuple = cap.surface_census()
        meta.signature = cap.signature
        meta.census = {
            "plane": census_tuple[0],
            "cylinder": census_tuple[1],
            "sphere": census_tuple[2],
            "cone": census_tuple[3],
            "torus": census_tuple[4],
            "bilinear": census_tuple[5],
            "bspline": census_tuple[6],
        }
        meta.all_analytic = cap.all_analytic()
        meta.build_ms = cap.build_ms
        meta.capture_ms = cap.capture_ms
        meta.volume = cap.volume
        meta.handle = cap if retain_handle else None

        ctx.cap = cap
        ctx.theta_device = theta.device
        ctx.theta_dtype = theta.dtype
        ctx.num_verts = verts.shape[0]
        ctx.meta = meta
        ctx.mark_non_differentiable(faces, attr_faces, face_ids)

        return verts, faces, normals, attr_faces, face_ids

    @staticmethod
    @once_differentiable
    def backward(  # type: ignore[override]
        ctx: Any,
        grad_verts: Optional[torch.Tensor],
        grad_faces: Optional[torch.Tensor],
        grad_normals: Optional[torch.Tensor],
        grad_attr_faces: Optional[torch.Tensor],
        grad_face_ids: Optional[torch.Tensor],
    ) -> tuple[Optional[torch.Tensor], None, None, None, None, None, None, None, None, None]:
        if grad_verts is None and grad_normals is None:
            return None, None, None, None, None, None, None, None, None, None

        v_bytes = (bytes(ctx.num_verts * 3 * 8) if grad_verts is None else
                   _world_gradient(grad_verts, ctx.mesh_frame))
        n_bytes = None if grad_normals is None else _world_gradient(grad_normals, ctx.mesh_frame)

        grad_theta_list, timing = ctx.cap.backward_with_normals_bytes(
            v_bytes, n_bytes
        )
        ctx.meta.backward_timing_ms = {
            "pullback_ms": timing[0],
            "synthesis_ms": timing[1],
            "contract_ms": timing[2],
            "total_ms": timing[3],
        }
        grad_theta = torch.tensor(
            grad_theta_list,
            device=ctx.theta_device,
            dtype=ctx.theta_dtype,
        )
        return grad_theta, None, None, None, None, None, None, None, None, None

"""PyTorch autograd.Function bridge to vcad-kernel-diff reverse-mode B-rep VJP."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Optional

import numpy as np
import torch
from torch.autograd.function import once_differentiable

from . import _dcad
from ._joined import JoinedCapture
from .mesh_frame import MeshFrame


def _mesh_positions(cap: _dcad.CaptureHandle | JoinedCapture, dtype: torch.dtype) -> np.ndarray:
    # Validate before transferring to the output device. Keep the double
    # capture for derivatives, STEP and a caller's higher precision retry.
    if dtype == torch.float32:
        return np.frombuffer(cap.vertices_f32_bytes(), dtype=np.float32).reshape(-1, 3).copy()
    return np.frombuffer(cap.vertices_f64_bytes(), dtype=np.float64).reshape(-1, 3).copy()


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


def _capture_for_forward(
    theta: torch.Tensor,
    rust_program: _dcad.Program,
    circle_segments: int,
    height_segments: int,
    expected_signature: Optional[_dcad.TopologySignature],
    pre_captured: Optional[_dcad.CaptureHandle | JoinedCapture],
    retain_for_grad: bool,
) -> _dcad.CaptureHandle | JoinedCapture:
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


class _PlateMoments(torch.autograd.Function):
    """Cache the four analytic sensitivities per parameter on first use."""

    @staticmethod
    def forward(ctx, theta, handle):
        ctx.handle = handle
        ctx.save_for_backward(theta)
        ctx.rates = None
        return theta.new_tensor(handle.plate_moments())

    @staticmethod
    @once_differentiable
    def backward(ctx, grad):
        (theta,) = ctx.saved_tensors
        if ctx.rates is None:
            ctx.rates = theta.new_tensor(ctx.handle.plate_moments_jacobian()).reshape(-1, 4)
        return (ctx.rates * grad).sum(dim=1), None


class _JoinedVolume(torch.autograd.Function):
    """First-order scalar pullback on a validated immutable capture."""

    @staticmethod
    def forward(ctx, theta, handle):
        ctx.handle = handle
        ctx.save_for_backward(theta)
        return theta.new_tensor(handle.solid_volume)

    @staticmethod
    @once_differentiable
    def backward(ctx, grad):
        (theta,) = ctx.saved_tensors
        rates = ctx.handle.solid_volume_pullback(grad.item())
        return theta.new_tensor(rates), None


class BRepDiffFunction(torch.autograd.Function):
    """Differentiable B-rep CAD forward/backward op backed by vcad-kernel-diff.

    Forward:
        Builds the exact B-rep solid at `theta` (or reuses a pre-captured
        `CaptureHandle`), captures a frozen tessellation plan, and returns
        `(verts, faces)` on `theta.device` in `mesh_dtype` (defaults to
        `theta.dtype`; pass `torch.float32` to keep `theta` in `float64` while
        feeding `float32` vertices to `nvdiffrast`).

    Backward:
        Marked `@once_differentiable`. Receives per-vertex gradients `dL/dV`,
        runs a single reverse-mode seam pullback in Rust, synthesizes/reuses
        surface seedings, and returns exact `dL/dtheta` in `theta.dtype`.
    """

    @staticmethod
    def forward(  # type: ignore[override]
        ctx: Any,
        theta: torch.Tensor,
        rust_program: _dcad.Program,
        circle_segments: int,
        height_segments: int,
        probe_h: float,
        expected_signature: Optional[_dcad.TopologySignature],
        meta: CaptureMeta,
        mesh_dtype: Optional[torch.dtype] = None,
        retain_handle: bool = False,
        pre_captured: Optional[_dcad.CaptureHandle | JoinedCapture] = None,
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

        verts_np = _mesh_positions(cap, out_dtype)
        faces_np = np.frombuffer(cap.triangles_u32_bytes(), dtype=np.uint32).reshape(-1, 3).astype(np.int32)

        verts = torch.from_numpy(verts_np).to(device=theta.device, dtype=out_dtype)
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
        ctx.probe_h = float(probe_h)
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
    ) -> tuple[Optional[torch.Tensor], None, None, None, None, None, None, None, None, None, None]:
        if grad_verts is None:
            return None, None, None, None, None, None, None, None, None, None, None

        grad_np = np.ascontiguousarray(
            grad_verts.detach().to(device="cpu", dtype=torch.float64).numpy(),
            dtype="<f8",
        )
        grad_theta_list, timing = ctx.cap.backward_bytes(grad_np.tobytes(), ctx.probe_h)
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
        return grad_theta, None, None, None, None, None, None, None, None, None, None


class _SignedDistance(torch.autograd.Function):
    """Contract active closest-point derivatives into a captured mesh."""

    @staticmethod
    def forward(ctx, vertices, points, handle):
        samples = handle.distance_samples(points.detach().reshape(-1, 3).to("cpu", torch.float64).tolist())
        n = len(samples)
        distances = vertices.new_tensor([s[0] for s in samples])
        indices = vertices.new_tensor([s[1] for s in samples], dtype=torch.long).reshape(n, 3)
        weights = vertices.new_tensor([s[2] for s in samples]).reshape(n, 3)
        gradients = vertices.new_tensor([s[3] or (0., 0., 0.) for s in samples]).reshape(n, 3)
        ctx.save_for_backward(indices, weights, gradients, distances == 0)
        ctx.count = vertices.shape[0]
        ctx.points_shape = points.shape
        ctx.points_dtype = points.dtype
        return distances.reshape(points.shape[:-1])

    @staticmethod
    @once_differentiable
    def backward(ctx, grad_distances):
        indices, weights, gradients, contact = ctx.saved_tensors
        upstream = grad_distances.reshape(-1)
        if torch.any(contact & (upstream != 0)):
            raise _dcad.DiffError("signed distance has no active direction at exact contact")
        point_grad = upstream[:, None] * gradients
        mesh_grad = None
        if ctx.needs_input_grad[0]:
            mesh_grad = point_grad.new_zeros((ctx.count, 3))
            contributions = -weights[:, :, None] * point_grad[:, None, :]
            mesh_grad.index_add_(0, indices.flatten(), contributions.reshape(-1, 3))
        return mesh_grad, point_grad.reshape(ctx.points_shape).to(ctx.points_dtype), None


class BRepDiffNormalsFunction(torch.autograd.Function):
    """Differentiable B-rep op returning watertight `(verts, faces)` PLUS
    split-corner analytical `(normals, attr_faces, face_ids)` for RGB/shading
    `nvdiffrast` rendering (`dr.rasterize` + `dr.interpolate`).

    Both `verts` (`(N, 3)`) and `normals` (`(C, 3)`) carry exact gradients back
    to `theta` in one unified reverse-mode seam pass.
    """

    @staticmethod
    def forward(  # type: ignore[override]
        ctx: Any,
        theta: torch.Tensor,
        rust_program: _dcad.Program,
        circle_segments: int,
        height_segments: int,
        probe_h: float,
        expected_signature: Optional[_dcad.TopologySignature],
        meta: CaptureMeta,
        mesh_dtype: Optional[torch.dtype] = None,
        retain_handle: bool = False,
        pre_captured: Optional[_dcad.CaptureHandle | JoinedCapture] = None,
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

        verts_np = _mesh_positions(cap, out_dtype)
        faces_np = np.frombuffer(cap.triangles_u32_bytes(), dtype=np.uint32).reshape(-1, 3).astype(np.int32)
        normals_np = np.frombuffer(cap.corner_normals_f64_bytes(), dtype=np.float64).reshape(-1, 3).copy()
        attr_faces_np = np.frombuffer(cap.attr_triangles_u32_bytes(), dtype=np.uint32).reshape(-1, 3).astype(np.int32)
        face_ids_np = np.frombuffer(cap.triangle_faces_u32_bytes(), dtype=np.uint32).astype(np.int32)

        verts = torch.from_numpy(verts_np).to(device=theta.device, dtype=out_dtype)
        faces = torch.from_numpy(faces_np).to(device=theta.device, dtype=torch.int32)
        normals = torch.from_numpy(normals_np).to(device=theta.device, dtype=out_dtype)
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
        ctx.probe_h = float(probe_h)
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
    ) -> tuple[Optional[torch.Tensor], None, None, None, None, None, None, None, None, None, None]:
        if grad_verts is None and grad_normals is None:
            return None, None, None, None, None, None, None, None, None, None, None

        if grad_verts is None:
            v_np = np.zeros((ctx.num_verts, 3), dtype="<f8")
        else:
            v_np = np.ascontiguousarray(
                grad_verts.detach().to(device="cpu", dtype=torch.float64).numpy(),
                dtype="<f8",
            )
        n_bytes: Optional[bytes] = None
        if grad_normals is not None:
            n_np = np.ascontiguousarray(
                grad_normals.detach().to(device="cpu", dtype=torch.float64).numpy(),
                dtype="<f8",
            )
            n_bytes = n_np.tobytes()

        grad_theta_list, timing = ctx.cap.backward_with_normals_bytes(
            v_np.tobytes(), n_bytes, ctx.probe_h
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
        return grad_theta, None, None, None, None, None, None, None, None, None, None
